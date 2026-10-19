# Reverse-foldable (4,10) PP parents

This directory holds 33 parent CSS codes with (J,L) = (4,10) and n from 120 to 850.
Each parent has a reversing involution that folds it into a non-CSS code of half the
length. Twenty parent distances are exact and 13 have only an upper bound. The
parent table is [PARENTS.md](PARENTS.md), and the machine-readable index is
[parent_catalogue.json](parent_catalogue.json). The (4,10) fold table, with the folds
of 23 of these parents, is [CATALOGUE.md](CATALOGUE.md); the fold conventions are in
[../README.md](../README.md). No claim is made that the parents are inequivalent,
optimal, or a complete list of the construction.

The plain-involution folds and their parents are in
[`codes/plain_fold`](../../plain_fold/README.md).

## Files

- `parents/`: one `CPM_CSS_V1` definition per parent, with explicit X and Z voltage
  arrays.
- `instances/`: parent parameters and the reversing involution, with the folded
  construction entry `source_folded_entry`.
- `distance/`: bounds and a parent X logical for each parent. A record with a lower
  bound adds a `lower_summary` of the search and the path and SHA-256 of each search
  output. A null lower bound means no lower bound is recorded.
- `folds/`: the exact distance record for the P40 fold `[[200,43,20]]`.
- `specs/`, `witnesses.json` and `catalogue.json`: the (4,10) folds defined by spec
  files and the fold catalogue, as in every family.
- `SHA256SUMS`: hashes of every JSON and CPM file in this directory.

The search outputs are not in this repository; each record names them by path and
SHA-256.

## Coordinates

Every parent has n = 10P and k = 2P + 6. The checks have row weight 10 and column
weight 4.

Parent coordinates are zero-based `q = 10*t + c`. Check row `(j,s)` meets
`q = 10*((s - E[j,c]) mod P) + c`. The reversing involution is

```text
pi(c,t) = (sigma[c], -t-B[sigma[c]] mod P).
```

The Z matrix is built from D with the same sign: row `(j,s)` meets
`10*((s - D[j,c]) mod P) + c`. D follows from `source_folded_entry.spec` as
`D[j][c] = (A[j] + B[c] - E[rho[j]][sigma[c]]) mod P`, and `spec.E` equals the
file's E. Keeping this D but lifting it with `s + D` gives checks that do not
commute.

The involution has no fixed points, exchanges the parent X and Z check spaces, and satisfies
`pi tau pi = tau^-1` for `tau(c,t) = (c,t+1)`. The X and Z distances are therefore
equal, and the stored X-sector witness and exclusion give the CSS distance.

`source_folded_entry` uses block-major coordinates `q = c*P + t`, with folded sites
ordered by increasing representatives `q < pi(q)`. Its `n`, `k` and `d_ub` describe
the folded code. `source_folded_entry.witness` lists indices into a vector of
length `2*n`: index `i < n` puts X on folded site `i`, and index `n + i` puts Z on
it. The folded checks are the folds of the parent X rows. The validator converts
these coordinates and checks the folded witness through its parent lift. A Pauli Y
occupies one folded site and two parent bits.

## Distance evidence

An exact parent distance combines a parent X logical of that weight with a completed
exclusion one weight below, which the record's `lower_summary` describes.

The P40 parent `[[400,86]]` has exact distance 22. Its lower bound comes from
`prior22.json`, named by SHA-256, which records completion of all 286 subtrees
through effective cutoff 20. Its upper bound is a weight-22 X logical checked against
`parents/reverse_j4l10_p40.cpm`.

The P40 fold `[[200,43]]` has exact distance 20.
[folds/reverse_j4l10_p40.json](folds/reverse_j4l10_p40.json) records the interval
20–20 and, in its `audit` block, the weight-20 folded witness and a summary of the
exhaustive cutoff-19 search: 168,897 tasks and 617,025,361 hash-chained journal
records. Its schemas are `reverse-fold-exact-distance-summary-v1` and
`reverse-fold-exact-distance-audit-v1`. The search pruned with the parent floor 22,
so it depends on the P40 parent distance above. The journals, the full audit reports
and the search sources are not in this repository.

The 13 upper-bound-only parents have no lower bound. Each upper bound is a parent X
logical that the validator checks. For P61, P73 and P85 these logicals come from
information-set and BP-OSD searches that force a nontrivial X logical. A large upper
bound is not evidence of an equally large distance.

Each distance record's `fold_upper_bound` bounds the folded code's distance. It is
the lighter of two fold logicals: the source table's folded witness
(`source_folded_entry.witness`, whose weight is `source_folded_entry.d_ub`) and the
fold of the parent witness. The validator checks both as nontrivial fold logicals.
For P61, P73 and P85 the folded parent witness is lighter (28, 34 and 32 against
34, 50 and 58).

## Validation

`scripts/validate_reverse_fold_j4l10_parents.py` uses only the Python standard library. It checks:

- both binary matrices, CSS commutation, ranks and check weights;
- the involution and the translation reversal;
- every logical witness, and the all-ones row combination that lets a search skip
  odd parent weights;
- each `lower_summary`: cutoff, parity rule, completion without a witness, and
  coverage of every root;
- for the P40 fold, the record's binding to the parent, the weight-20 folded witness,
  and the audit's completeness fields.

It does not open or replay the search outputs. The records are validated outputs of
exhaustive search programs and are not SAT, DRAT or proof-assistant traces.

From the repository root:

```sh
python3 scripts/validate_reverse_fold_j4l10_parents.py
python3 -m unittest discover -s scripts -p 'test_reverse_fold_j4l10_parents.py'
make validate
```
