#!/usr/bin/env python3
"""Validate the J3L10 plain-fold code algebra, witnesses and exclusion-record summaries.

Exclusion outputs are kept outside the repository. Distance records name them
by SHA-256 and carry summaries, which are checked. The solver is not run.
"""
from __future__ import annotations
import argparse
from collections import Counter
from pathlib import Path
import fold_common as a

DEFAULT = Path(__file__).resolve().parents[1]/'codes/plain_fold/j3l10'
FLAGS = ['--orbit-order','--action-packing','--dynamic-capacity','--family-capacity','--type-budget']


def load_parent(path):
    tokens = path.read_text().split()
    a.require(tokens[0] == 'CPM_CSS_V1','Wrong CPM header')
    p,l,jx,jz = map(int,tokens[2:6])
    a.require(p > 0 and (l,jx,jz) == (10,3,3),'Wrong PP family')
    values = list(map(int,tokens[6:]))
    a.require(len(values) == 60 and all(0 <= v < p for v in values),'Bad exponents')
    rows = [values[i:i+10] for i in range(0,60,10)]
    def lift(matrix):
        return [sum(1 << (((t-v)%p)*10+col) for col,v in enumerate(row)) for row in matrix for t in range(p)]
    return tokens[1],p,rows[:3],rows[3:],lift(rows[:3]),lift(rows[3:])


def parent_exclusion(raw, name, p, hx, hz, d):
    a.require((raw['instance'],raw['P'],raw['n'],raw['base_columns']) == (name,p,10*p,10),'Parent proof identity mismatch')
    a.require(raw['mode'] == 'css' and raw['side'] == 'X','Wrong parent proof sector')
    a.require(raw['complete'] and not raw['found'] and raw['witness'] is None,'Nonterminal parent exclusion')
    a.require(raw['qc_root_reduction'] and raw['root_start'] == 0 and raw['root_end'] == 10 and
              raw['completed_roots'] == list(range(10)),'Incomplete parent roots')
    parity_rows = raw['kernel_even_weight_rows']
    a.require(all(type(i) is int and 0 <= i < len(hz) for i in parity_rows),'Invalid parity certificate indices')
    word = 0
    for i in parity_rows: word ^= hz[i]
    a.require(word == (1 << (10*p))-1 and raw['kernel_even_weight'],'Invalid parent parity certificate')
    a.require(raw['max_weight'] == d-1 and raw['effective_max_weight'] == d-2,'Parent cutoff does not bracket distance')


def validate_exclusion(root, code, distance, roots):
    bundle = a.external(distance['folded_exclusion'])
    a.require(bundle['schema'] == 'plain-folded-translation-exclusion-bundle-v1','Wrong exclusion bundle')
    a.require(bundle['task_id'] == code['task_id'] and bundle['source_case_id'] == code['source_case_id'],
              'Bundle belongs to another realization')
    cutoff,n = distance['exact_distance']-1,code['n']
    a.require(bundle['cutoff'] == cutoff and bundle['import_validation'] == 'passed',
              'Unvalidated or wrong cutoff bundle')
    provenance = a.external(distance['provenance'])
    a.require(provenance['task_id'] == code['task_id'] and provenance['input_parent_sha256'] == code['parent']['cpm_sha256'],
              'Provenance input mismatch')
    a.require(provenance['folded_exclusion_sha256'] == distance['folded_exclusion']['sha256'],'Provenance/result mismatch')
    a.require(bundle['case_sha256'] == provenance['case_sha256'],'Input identity mismatch')
    pi = [0]*(2*n)
    for q,r in zip(code['fold_representatives'],code['fold_partners']): pi[q],pi[r] = r,q
    import hashlib
    pair_sha = hashlib.sha256((' '.join(map(str,pi))+'\n').encode()).hexdigest()
    expected_inputs = {'parent.cpm':code['parent']['cpm_sha256'],'pi.txt':pair_sha}
    a.require(bundle['input_sha256'] == expected_inputs,'Wrong actual involution or matrix pin')
    intervals = [piece['interval'] for piece in bundle['pieces']]
    if bundle['variant'] == 'full_root':
        a.require(intervals == [[0,3*n]],'Incomplete full-root interval')
    else:
        a.require(bundle['variant'] == 'root_partition','Unknown exclusion variant')
        a.require(intervals == [list(t) for t in zip(roots,roots[1:]+[3*n])],
                  'Missing, overlapping or mismatched root partition')
    a.require(bundle['required_pieces'] == len(intervals),'Piece count mismatch')
    build = bundle['build']
    for value in (build['manifest_sha256'],build['binary_sha256'],*build['sources'].values()):
        a.require(isinstance(value,str) and len(value)==64 and set(value)<=set('0123456789abcdef'),'Invalid build hash')
    a.require(set(build['sources']) >= {'solver.cpp','sparse_cpm_distance_core.hpp','exact_packing_bound.hpp'},
              'Missing solver/header identity')
    a.require(build['compiler_flags'] == ['-O3','-DNDEBUG','-std=c++20','-pthread'],'Wrong build flags')
    for piece in bundle['pieces']:
        lo,hi = piece['interval']
        raw = a.external(piece['result'])
        receipt = piece['receipt']
        a.require(receipt['status']=='finished' and receipt['cutoff']==cutoff and receipt['interval']==[lo,hi],
                  'Nonterminal or wrong-cutoff invocation')
        a.require(receipt['case_sha256']==bundle['case_sha256'] and receipt['input_sha256']==expected_inputs and
                  receipt['build_manifest_sha256']==build['manifest_sha256'] and receipt['flags']==FLAGS and
                  receipt['result_sha256']==piece['result']['sha256'],'Invocation provenance mismatch')
        expected = dict(schema='folded-j3l10-translation-frontier-v1',search_mode='frontier',
            parent_n=2*n,folded_n=n,folded_k=code['k'],parent_distance=code['parent']['exact_distance'],
            max_symbol_weight=cutoff,target_symbol_weight=cutoff,target_y=-1,target_single=-1,
            target_parent_hamming_weight=-1,root_action_start=lo,root_action_end=hi,
            class_priority='translation-y-first',orbit_order=True,experimental_action_packing=True,
            experimental_dynamic_capacity=True,experimental_family_capacity=True,experimental_type_budget=True,
            complete=True,found=False,witness=None)
        for key,value in expected.items():
            a.require(raw.get(key)==value,'Exclusion field mismatch: '+key)
        a.require(raw['completed_root_actions']==list(range(lo,hi)) and raw['completed_root_count']==hi-lo,
                  'Incomplete root coverage')
        for source in (piece['source_result'],piece['source_receipt']):
            a.require(len(source['sha256'])==64,'Missing original source hash')
        a.require(piece['source_result']['sha256']==piece['result']['sha256'],'Raw proof was changed during export')


def validate_case(root, entry):
    code = a.read(a.referenced(root,entry['definition']))
    distance = a.read(a.referenced(root,entry['distance_record']))
    parent = a.referenced(root,entry['parent_cpm'])
    name,p,e,d,hx,hz = load_parent(parent)
    a.require(code['schema']=='plain-folded-pp-code-v1' and distance['schema']=='plain-folded-pp-distance-record-v1',
              'Wrong definition/distance schema')
    a.require(code['task_id']==distance['task_id']==entry['task_id'] and code['parent']['instance']==name,'Code identity mismatch')
    a.require((code['J'],code['L'],code['P'])==(entry['J'],entry['L'],entry['P'])==(3,10,p),'Wrong family label')
    n = 5*p
    bx,bz = a.basis(hx),a.basis(hz)
    a.require(all(a.popcount(x&z)%2==0 for x in hx for z in hz),'Parent checks anticommute')
    a.require(code['parent']['n']==2*n and code['parent']['k']==2*n-len(bx)-len(bz),'Parent rank mismatch')
    a.require(code['parent']['cpm_sha256']==distance['parent_cpm_sha256']==a.sha(parent),'Parent hash mismatch')
    for matrix in (e,d):
        a.require(all(len({(matrix[i][l]-matrix[j][l])%p for l in range(10)})==10 for i in range(3) for j in range(i)),
                  'Parent same-side four-cycle')
    mixed = [sorted(Counter((z[l]-x[l])%p for l in range(10)).values()) for x in e for z in d]
    a.require(all(all(c%2==0 for c in cell) for cell in mixed),'Odd mixed-check multiplicity')
    a.require(code['strict_pair_partition']==all(cell==[2]*5 for cell in mixed),'Strictness label mismatch')
    sigma,b = code['plain_involution']['sigma'],code['plain_involution']['B']
    a.require(sorted(sigma)==list(range(10)) and len(b)==10 and all(type(v)is int and 0<=v<p for v in b),'Invalid block map')
    pi = [((q//10-b[sigma[q%10]])%p)*10+sigma[q%10] for q in range(2*n)]
    tau = [((q//10+1)%p)*10+q%10 for q in range(2*n)]
    a.require(all(pi[q]!=q and pi[pi[q]]==q and pi[tau[q]]==tau[pi[q]] for q in range(2*n)),
              'Not a fixed-point-free plain involution')
    a.require(len(bx)==len(bz) and all(a.member(a.permute(h,pi),bz) for h in hx),'Check-space exchange failed')
    a.require(set(a.permute(h,tau) for h in hx)==set(hx) and set(a.permute(h,tau) for h in hz)==set(hz),
              'Parent translation failed')
    reps = [q for q in range(2*n) if q<pi[q]]
    a.require(code['fold_representatives']==reps and code['fold_partners']==[pi[q] for q in reps],'Wrong fold coordinates')
    checks = [a.fold(h,reps,pi) for h in hx]
    expected = [dict(x=a.support(x),z=a.support(z),pauli_weight=a.popcount(x|z)) for x,z in checks]
    a.require(code['checks']==expected,'Explicit checks do not reconstruct')
    a.require(all((a.popcount(x&v)+a.popcount(z&u))%2==0 for x,z in checks for u,v in checks),'Noncommuting fold')
    words = [x|(z<<n) for x,z in checks]
    span = a.basis(words)
    a.require(code['n']==entry['n']==n and code['k']==entry['k']==n-len(span) and 2*code['k']==code['parent']['k'],
              'Folded rank mismatch')
    a.require(code['independent_check_indices']==a.independent_indices(words),'Independent basis mismatch')
    a.require(code['max_check_weight']==entry['max_check_weight']==max(c['pauli_weight'] for c in expected),
              'Generator weight mismatch')
    roots = a.orbit_roots([a.action(tau,reps,pi)])
    a.require(code['verification_symmetry']==dict(kind='translation_only',root_actions=roots,
        action_orbit_count=len(roots),class_priority='translation-y-first'),'Wrong symmetry audit')
    a.require(len(roots)==(15 if p%2 else 16),'Unexpected action-orbit count')
    pd = code['parent']['exact_distance']
    parent_exclusion(a.external(distance['parent_exclusion']),name,p,hx,hz,pd)
    witness = a.vector(distance['parent_witness_support'],2*n)
    a.require(a.popcount(witness)==pd and all(a.popcount(witness&h)%2==0 for h in hz) and not a.member(witness,bx),
              'Invalid parent distance witness')
    validate_exclusion(root,code,distance,roots)
    witness = distance['folded_witness']
    word = a.vector(witness['parent_support'],2*n)
    x,z = a.fold(word,reps,pi)
    a.require(witness['x']==a.support(x) and witness['z']==a.support(z),'Folded witness coordinate mismatch')
    a.require(all(a.popcount(word&h)%2==0 for h in hz) and not a.member(word,bx),'Invalid parent lift of logical')
    a.require(all((a.popcount(x&v)+a.popcount(z&u))%2==0 for u,v in checks) and not a.member(x|(z<<n),span),
              'Folded witness is not a logical')
    weight = a.popcount(x|z)
    a.require(weight==code['exact_distance']==entry['d']==distance['exact_distance']==distance['lower_bound']==distance['upper_bound'],
              'Exact distance mismatch')
    a.require(entry['distance_status']==distance['status']=='exact','Nonexact row')
    return code


def validate_catalogue(root=DEFAULT):
    root = root.resolve()
    cat = a.read(root/'catalogue.json')
    a.require(cat['schema']=='plain-folded-pp-j3l10-catalogue-v1' and cat['family']==dict(J=3,L=10),'Wrong family catalogue')
    a.checksums(root)
    entries = cat['codes']
    a.require(len(entries)==len({r['task_id'] for r in entries})==cat['exact_count']==25,'Missing or duplicate realizations')
    a.require(cat['excluded_pending']==[],'Unexpected pending cases')
    a.require({r['definition']['path'] for r in entries}=={str(p.relative_to(root)) for p in (root/'instances').glob('*.json')},
              'Uncatalogued instance')
    for row in entries: validate_case(root,row)
    groups = {(r['n'],r['k']) for r in entries}
    selected = [r for r in entries if r['selected']]
    a.require(len(groups)==len(selected)==cat['selected_count']==16 and {(r['n'],r['k']) for r in selected}==groups,
              'Incorrect selected parameter coverage')
    a.require(all(row['d']==max(r['d'] for r in entries if (r['n'],r['k'])==(row['n'],row['k'])) for row in selected),
              'Selection does not maximize verified distance within a parameter group')
    return len(entries)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--directory',type=Path,default=DEFAULT)
    print('OK:',validate_catalogue(p.parse_args().directory),'exact J3L10 plain folds')
