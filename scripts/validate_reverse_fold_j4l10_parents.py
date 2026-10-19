#!/usr/bin/env python3
"""Check the reverse-foldable (4,10) parents in codes/reverse_fold/j4l10.

Reconstructs the physics and checks the logical witnesses and the compact
lower-bound summaries. The search outputs are external, named by digest, and
not read here; this does not rerun the searches and is not a proof checker.
"""
from __future__ import annotations

import argparse
import re
from collections import Counter
from pathlib import Path

import fold_common as a

DEFAULT = Path(__file__).resolve().parents[1] / 'codes/reverse_fold/j4l10'
PERIODS = [12,14,16,18,20,22,24,25,26,27,28,29,30,31,32,33,34,35,36,
           37,38,39,40,41,43,44,45,46,47,49,61,73,85]
P40_PRIOR_SHA = '3dc48f2d1e67425add6fcd41badb0d96d1b71fd6eaab4c970cbe83bebbfd2dd4'


def load_parent(path):
    tokens = path.read_text().split()
    a.require(len(tokens) == 86 and tokens[0] == 'CPM_CSS_V1', 'Invalid CPM file')
    p, ell, jx, jz = map(int, tokens[2:6])
    a.require(p in PERIODS and (ell,jx,jz) == (10,4,4), 'Wrong parent family')
    values = list(map(int,tokens[6:]))
    a.require(all(0 <= x < p for x in values), 'Invalid voltage')
    arrays = [values[i:i+10] for i in range(0,80,10)]
    def lift(rows):
        return [sum(1 << (10*((t-e)%p)+c) for c,e in enumerate(row))
                for row in rows for t in range(p)]
    return dict(name=tokens[1],P=p,n=10*p,ex=arrays[:4],ez=arrays[4:],
                hx=lift(arrays[:4]),hz=lift(arrays[4:]))


def logical(model, witness):
    word = a.vector(witness['support'],model['n'])
    a.require(word and a.popcount(word) == witness['weight'], 'Wrong witness weight')
    a.require(all(a.popcount(word&h)%2 == 0 for h in model['hz']), 'Nonzero logical syndrome')
    a.require(not a.member(word,a.basis(model['hx'])), 'Witness is a stabilizer')
    return word


def external(ref):
    """A search output kept outside Git, named by its digest and never opened."""
    a.require(isinstance(ref, dict) and str(ref.get('path', '')).startswith('evidence/') and
              re.fullmatch('[0-9a-f]{64}', str(ref.get('sha256', ''))) is not None,
              'Invalid external evidence reference')


def validate_upper_evidence(root, record, model):
    """A heuristic search contributes only the checked witness in the record."""
    reference = record.get('upper_evidence')
    if reference is not None:
        external(reference['certificate'] if 'kind' in reference else reference)


def validate_evidence(root, record, model):
    ev = record['lower_evidence']
    if ev is None:
        a.require(record['status'] == 'upper_bound_only' and record['lower_bound'] is None
                  and record['exact_distance'] is None, 'Unsupported lower-bound claim')
        return
    lower = record['lower_bound']
    a.require(type(lower) is int and 0 < lower <= record['upper_bound'], 'Invalid bounds')
    for key in ('summary', 'merge', 'certificate'):
        if key in ev: external(ev[key])
    for ref in ev.get('results', []): external(ref)
    s = record['lower_summary']; cutoff = lower-1
    a.require(s['searched_max_weight'] == cutoff, 'Lower-bound cutoff mismatch')
    # validate_case proves the even-weight kernel for every parent, so a search
    # that skipped odd weights lost nothing.
    a.require(s['effective_max_weight'] == cutoff-int(s['kernel_even_weight'] and cutoff%2),
              'Cutoff/parity inconsistency')
    a.require(s['complete'] is True and s['found'] is False, 'Nonterminal exclusion')
    a.require(s['covered_roots'] == list(range(10 if s['qc_root_reduction'] else model['n'])),
              'Incomplete or duplicate root coverage')
    if ev['kind'] == 'full_roots':
        a.require(len(ev['results']) == s['search_iterations'] > 0, 'Missing search iteration')
    elif ev['kind'] == 'root_shards':
        a.require(ev['input_cpm_sha256'] == record['parent_cpm_sha256'], 'Root merge input mismatch')
        a.require(s['qc_root_reduction'] is True and len(ev['results']) == s['root_shards'] == 10,
                  'Missing root shard')
    elif ev['kind'] == 'archived_prior22':
        a.require(ev['certificate']['sha256'] == P40_PRIOR_SHA and model['P'] == 40 and lower == 22,
                  'Wrong authenticated P40 archive')
        a.require(s['completed_tasks'] == s['expected_tasks'] == 286, 'Incomplete P40 task coverage')
        if record['exact_distance'] is None:
            a.require(record['status'] == 'bounded' and record['upper_bound'] == 24,
                      'P40 interval incorrectly made exact')
        else:
            # Exactness may only arise from the upper bound descending to the archived
            # lower bound on a checked weight-22 logical. The cutoff-22 exclusion is not
            # completed here, so the upper endpoint 24 is never promotable this way.
            a.require(record['status'] == 'exact' and
                      record['exact_distance'] == record['upper_bound'] == lower == 22 ==
                      record['witness']['weight'], 'P40 interval incorrectly made exact')
            a.require(record['upper_evidence']['kind'] == 'checked_witness22',
                      'Unknown P40 upper-bound evidence')
    else:
        raise ValueError('Unknown evidence kind')
    if ev['kind'] != 'archived_prior22':
        a.require(record['status'] == 'exact' and lower == record['upper_bound'] == record['exact_distance'],
                  'Exact status does not follow from evidence')


def validate_fold(root, entry, model, code, record):
    """Recheck the fold's audit summary; its journals are external and not replayed."""
    fold = a.read(a.referenced(root, entry['fold_distance_record'])); audit = fold['audit']
    original = code['source_folded_entry']; n, k = original['n'], original['k']
    a.require(fold['schema'] == 'reverse-fold-exact-distance-summary-v1' and
              fold['code']['code_sha256'] == audit['code_sha256'] == entry['parent_cpm']['sha256'],
              'fold record belongs to another parent')
    a.require((fold['code']['folded_n'],fold['code']['folded_k']) == (audit['folded_n'],audit['folded_k']) == (n,k),
              'fold dimension mismatch')
    pi = code['reverse_involution']['permutation_sheet_major']; weights = []
    for w in audit['witnesses']:
        support = w['parent_support']; logical(model,dict(support=support,weight=len(support)))
        sites = {min(q,pi[q]) for q in support}; both = set(support)
        y = sum(pi[q] in both for q in support)//2
        a.require((w['actual_symbol_weight'],w['actual_y'],w['parent_weight']) == (len(sites),y,len(support)),
                  'fold witness metadata mismatch')
        weights.append(len(sites))
    upper = fold['upper_bound']
    a.require(weights and min(weights) == upper == audit['folded_upper_bound'] <= original['d_ub'],
              'fold witness does not meet the upper bound')
    a.require(audit['search_exhausted'] is True and audit['validation_gate_passed'] is True and
              audit['complete_tasks'] == audit['initial_tasks'] and audit['remaining_prefixes'] == 0,
              'fold audit is incomplete')
    # The folded search prunes with the parent floor, so the floor must be proved.
    a.require(audit['parent_lower_bound_used'] == record['exact_distance'],
              'fold search used a parent floor other than the exact parent distance')
    lower = audit['cutoff']+1
    a.require(fold['lower_bound'] == audit['folded_lower_bound'] == lower,
              'fold lower bound does not follow from the cutoff')
    a.require(fold['status'] == audit['status'] == 'exact' and
              fold['exact_distance'] == audit['folded_exact_distance'] == lower == upper and
              (fold['interval_history'][-1]['lower'],fold['interval_history'][-1]['upper']) == (lower,upper),
              'fold is not exact')
    a.require(entry['fold_distance'] == dict(n=n,k=k,status='exact',lower_bound=lower,upper_bound=upper,
                                             exact_distance=lower), 'Catalogue fold distance mismatch')


def validate_case(root, entry):
    parent = a.referenced(root,entry['parent_cpm']); model = load_parent(parent)
    code = a.read(a.referenced(root,entry['definition']))
    record = a.read(a.referenced(root,entry['distance_record']))
    a.require(code['schema'] == 'reverse-foldable-pp-parent-v1' and
              record['schema'] == 'reverse-foldable-pp-parent-distance-v1', 'Wrong case schema')
    p,n = model['P'],model['n']; original = code['source_folded_entry']; spec = original['spec']
    a.require(code['id'] == record['id'] == entry['id'] == f'reverse_j4l10_p{p}', 'Wrong case identity')
    a.require(record['source_entry_id'] == f'j4l10_p{p}' and model['name'] == f'folded_table_j4l10_p{p}',
              'Wrong source identity')
    a.require((code['J'],code['L'],code['P']) == (entry['J'],entry['L'],entry['P']) == (4,10,p),
              'Wrong family metadata')
    a.require(original['family'] == 'j4l10' and (original['J'],original['L'],original['P'],spec['P']) == (4,10,p,p),
              'Wrong source row')
    a.require(spec['E'] == model['ex'] and model['ez'] == [[(-spec['E'][spec['rho'][j]][spec['sigma'][c]]+
                  spec['A'][j]+spec['B'][c])%p for c in range(10)] for j in range(4)], 'CPM/spec mismatch')
    hx,hz = model['hx'],model['hz']; rx,rz = len(a.basis(hx)),len(a.basis(hz))
    a.require(rx == rz == 4*p-3 and code['rank_x'] == rx and code['rank_z'] == rz, 'Rank mismatch')
    a.require((code['n'],code['k']) == (entry['n'],entry['k']) == (n,n-rx-rz) and
              (original['n']*2,original['k']*2) == (n,n-rx-rz), 'Parent/fold dimension mismatch')
    a.require(all(a.popcount(x&z)%2 == 0 for x in hx for z in hz), 'CSS anticommutation')
    a.require(all(a.popcount(h) == 10 for h in hx+hz) and code['check_weight'] == entry['check_weight'] == 10
              and code['column_weight'] == entry['column_weight'] == 4, 'Check-weight metadata mismatch')
    for rows in (hx,hz):
        a.require(all(sum((h>>q)&1 for h in rows) == 4 for q in range(n)), 'Column-weight mismatch')
    pi = [10*((-t-spec['B'][spec['sigma'][c]])%p)+spec['sigma'][c] for t in range(p) for c in range(10)]
    a.require(code['reverse_involution']['permutation_sheet_major'] == pi and
              all(pi[q] != q and pi[pi[q]] == q for q in range(n)), 'Invalid reversing involution')
    tau = [10*((q//10+1)%p)+q%10 for q in range(n)]
    a.require(all(pi[tau[pi[q]]] == 10*((q//10-1)%p)+q%10 for q in range(n)), 'Translation not reversed')
    a.require({a.permute(h,pi) for h in hx} == set(hz), 'Check exchange failed')
    ones = 0
    for h in hz[:p]: ones ^= h
    a.require(ones == (1<<n)-1, 'Parent even-weight kernel failed')
    # Source folded sites are ordered in block-major coordinates, unlike CPM search coordinates.
    blockpi = [spec['sigma'][q//p]*p+(-q%p-spec['B'][spec['sigma'][q//p]])%p for q in range(n)]
    reps = [q for q in range(n) if q < blockpi[q]]; nf = n//2
    v = a.vector(original['witness'],n); xs,zs = a.support(v&((1<<nf)-1)),a.support(v>>nf)
    support = sorted([(reps[i]%p)*10+reps[i]//p for i in xs]+
                     [(blockpi[reps[i]]%p)*10+blockpi[reps[i]]//p for i in zs])
    logical(model,dict(support=support,weight=len(support)))
    a.require(len(set(xs)|set(zs)) == original['d_ub'], 'Original folded witness mismatch')
    a.require(record['parent_cpm_sha256'] == a.sha(parent), 'Distance/input pin mismatch')
    logical(model,record['witness'])
    a.require(record['witness']['weight'] == record['upper_bound'] <= len(support), 'Wrong parent upper bound')
    # Fold upper bound: the lighter of the source's folded witness and the folded parent witness,
    # each checked as a nontrivial logical of the fold (sheet-major coordinates, sites q < pi(q)).
    sites = [q for q in range(n) if q < pi[q]]; nf = len(sites)
    folded_checks = [a.fold(h,sites,pi) for h in hx]
    folded_span = a.basis([x|(z<<nf) for x,z in folded_checks])
    def fold_weight(parent_support):
        x,z = a.fold(a.vector(parent_support,n),sites,pi)
        a.require(all((a.popcount(x&cz)+a.popcount(z&cx))%2 == 0 for cx,cz in folded_checks) and
                  not a.member(x|(z<<nf),folded_span), 'Folded witness is not a nontrivial fold logical')
        return a.popcount(x|z)
    a.require(record['fold_upper_bound'] == min(fold_weight(support),fold_weight(record['witness']['support'])),
              'Wrong fold upper bound')
    validate_upper_evidence(root,record,model)
    validate_evidence(root,record,model)
    if 'fold_distance_record' in entry:
        validate_fold(root,entry,model,code,record)
    for key in ('status','lower_bound','upper_bound','exact_distance'):
        a.require(entry['distance'][key] == record[key], 'Catalogue distance mismatch: '+key)
    return code


def validate_catalogue(root=DEFAULT):
    root = root.resolve(); cat = a.read(root/'parent_catalogue.json')
    a.require(cat['schema'] == 'reverse-foldable-pp-parent-catalogue-v1' and
              cat['family'] == dict(J=4,L=10) and cat['object'] == 'parent_css', 'Wrong catalogue')
    a.checksums(root)
    entries = cat['codes']
    a.require([e['P'] for e in entries] == PERIODS and len({e['id'] for e in entries}) == 33,
              'Missing or duplicate catalogue case')
    for directory,key in [('parents','parent_cpm'),('instances','definition'),('distance','distance_record')]:
        a.require({e[key]['path'] for e in entries} == {str(p.relative_to(root)) for p in (root/directory).glob('*')},
                  'Uncatalogued or missing '+directory+' file')
    folds = {e['fold_distance_record']['path'] for e in entries if 'fold_distance_record' in e}
    a.require(folds == {str(p.relative_to(root)) for p in (root/'folds').glob('*')},
              'Uncatalogued or missing folds file')
    for entry in entries: validate_case(root,entry)
    if cat.get('upper_witness_campaign') is not None:
        external(cat['upper_witness_campaign'])
    counts = Counter(e['distance']['status'] for e in entries)
    a.require(cat['counts'] == dict(total=33,exact=counts['exact'],bounded=counts['bounded'],
                                  upper_bound_only=counts['upper_bound_only']), 'Incorrect counts')
    return len(entries)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=DEFAULT)
    print('OK:',validate_catalogue(parser.parse_args().directory),'reverse-foldable J4L10 parents')
