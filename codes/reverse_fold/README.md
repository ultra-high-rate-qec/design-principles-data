# Reversing-involution folds

Each code here is a non-CSS code obtained by folding a parent CSS pair-partition code
with a reversing involution. The fold has half the parent's length. The 113 folds are
grouped by the parent's (J,L), one directory per family.

| (J,L) | folds | exact | bracketed | upper bound only |
|---|---:|---:|---:|---:|
| [(3,8)](j3l8/CATALOGUE.md) | 17 | 17 | 0 | 0 |
| [(3,10)](j3l10/CATALOGUE.md) | 13 | 13 | 0 | 0 |
| [(3,12)](j3l12/CATALOGUE.md) | 13 | 13 | 0 | 0 |
| [(3,14)](j3l14/CATALOGUE.md) | 8 | 8 | 0 | 0 |
| [(4,10)](j4l10/CATALOGUE.md) | 32 | 14 | 11 | 7 |
| [(4,12)](j4l12/CATALOGUE.md) | 15 | 6 | 8 | 1 |
| [(4,14)](j4l14/CATALOGUE.md) | 8 | 3 | 5 | 0 |
| [(4,16)](j4l16/CATALOGUE.md) | 7 | 0 | 7 | 0 |

The (4,10) family includes `[[95,22,11]]` (P19), the code of the circuit-level
results, and the exact `[[200,43,20]]` (P40). The (4,12) family includes the exact
`[[186,65,14]]` (P31), whose parent is the `[[372,130,16]]` code
[`plain412_original_p31.cpm`](../plain_fold/j4l12/parents/plain412_original_p31.cpm),
which also has a plain-involution fold.

## Files

- `catalogue.json`: the family index. It pins each family catalogue by SHA-256 and
  gives its counts, and its `fold_rule` states the construction below.
- `<family>/catalogue.json`: one entry per fold with P, n, k, the recorded distance
  and a `definition` reference with its SHA-256.
- `<family>/CATALOGUE.md`: the same table in Markdown.
- `<family>/specs/<id>.json`: a fold defined by its spec.
- `<family>/witnesses.json`: a fold logical at the recorded upper bound for every
  spec file of the family.
- `<family>/SHA256SUMS`: hashes of every JSON and CPM file in the family directory.
- `j4l10/`: also holds the 33 reverse-foldable (4,10) parents with their distance
  records and the P40 fold record; see [j4l10/README.md](j4l10/README.md). Its
  catalogue points 23 folds at the parent instance files, whose
  `source_folded_entry.spec` is the spec.

## Rebuilding a fold

A spec holds `P`, the exponent array `E` (J rows, L columns) and the parameters `rho`,
`sigma`, `A` and `B`. In block-major parent coordinates `q = c*P + t`, parent X row
`(j,s)` meets column `c*P + ((s - E[j][c]) mod P)`, and the parent Z array
`D[j][c] = (A[j] + B[c] - E[rho[j]][sigma[c]]) mod P` is lifted the same way. The
involution is `pi(c*P + t) = sigma[c]*P + ((-t - B[sigma[c]]) mod P)`. Folded site `i`
pairs the `i`-th smallest `q` with `q < pi(q)` with its partner `pi(q)`. The folded
checks are the parent X rows, with the representative bit as X and the partner bit as
Z. The fold has `n = L*P/2` and `k = n - rank(folded checks)`.

In `witnesses.json`, `x` and `z` are the X and Z supports on the folded sites, and a
site in both carries a Y. Weight counts each site once.

## Distances

`distance.status` is `exact`, `bracketed` (a proved lower bound below the upper bound)
or `upper_bound_only`. `certificate_search_nodes` is the size of the completed
lower-bound search. The exact P40 entry names its lower-bound record,
`folds/reverse_j4l10_p40.json`, in `lower_bound_record`.

The P19 and P31 spec files add a `lower_bound_summary` of the external search that
excludes every weight below the lower bound. The P31 summary gives the search's code
hash, `code_sha256_16`, which the validator recomputes from the rebuilt fold. The
search outputs are not in this repository, so the lower bounds are not checked here.

The circuit-level results for `[[95,22,11]]` and `[[186,65,14]]` are in
[`decoding/circuit_level/`](../../decoding/circuit_level/README.md).

## Validation

`scripts/validate_reverse_fold.py` rebuilds every fold from its spec. For each family
it checks the checksums, the catalogue against each definition, the parent
commutation, that the involution is fixed-point free and exchanges the parent X and Z
checks, the folded commutation, n and k, the distance records, the lower-bound
summaries and every witness. It also checks the family index.
`scripts/validate_reverse_fold_j4l10_parents.py` checks the (4,10) parents.
`make validate` runs both.
