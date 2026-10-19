# J3L10 plain-involution folds

This directory holds 25 folded codes from `(J,L)=(3,10)` parents. All parent
and folded distances are exact. Sixteen realizations are selected, one per
`(n,k)`, and marked `selected: true` in [catalogue.json](catalogue.json). The
other nine are alternatives with their own matrices and involutions. The
[parameter table](CATALOGUE.md) lists both groups with links to each file.

Selection takes the largest verified distance at fixed `(n,k)`. On a tie it
prefers a realization from the `main` source group. Each definition records
its source group (`source_group`: `main`, `topology`, `odd` or `expanded`)
and a realization label (`source_case_id`).

## Files

- `catalogue.json`: parameters, selection flags, distance status and file
  references.
- `instances/<id>.json`: the folded code definition.
  - `checks` and `independent_check_indices` give the sparse X and Z supports.
  - `fold_representatives`, `fold_partners` and `plain_involution` give the
    fold.
  - The remaining fields record dimensions, weights and translation roots.
- `parents/<id>.cpm`: parent CPM definition. The internal parent instance name
  is kept separately from the exported realization ID.
- `distance/<id>.json`: exact bounds, parent and folded physical witnesses, and
  references to the parent exclusion, the folded coverage bundle and the source
  provenance. Each reference names a file under `evidence/` by path and SHA-256
  and embeds a `summary` with the fields the validator checks.
- `SHA256SUMS`: hashes of every JSON and CPM file in this directory.

Each `provenance` summary identifies the parent, the case and the folded
exclusion by SHA-256.

## Coordinates

The check format, sign convention and fold map are described in the
[family README](../README.md#conventions), with `L = 10`.

## Distance evidence

Each parent lower bound comes from an exhaustive X sector exclusion and its
even-weight certificate. A nontrivial parent witness attains the matching
upper bound. The fixed-point-free involution exchanges the parent X and Z
check spaces, so the distance is the same in both sectors.

Folded exclusions use the same parent and involution. The folded weight counts
occupied pairs, with Y counted once, and differs from the parent Hamming
weight. Translation acts on the folded qubits as a weight-preserving
permutation, possibly with local X/Z swaps. The single-site Pauli actions form
16 orbits for even P and 15 for odd P. The searches start from one root per
orbit and use no reflection reduction.

The folded exclusion summaries have two forms.

- 20 realizations have one completed full-root exclusion through `d-1`.
- 5 realizations have sixteen completed root intervals through `d-1`.
  Their `folded_exclusion` summary is an aggregate coverage index. The
  intervals cover every physical action index exactly once, and each contains
  one symmetry root.

The validator checks every interval and its receipt. Each folded exclusion
summary records the result of the import check on the search outputs
(`import_validation`: `passed`).

## Validation

The validator reconstructs the physical algebra and checks the recorded
coverage and witnesses. It does not rerun the distance searches. The
[family README](../README.md#distances-and-validation) states what this leaves
unverified. Validation needs only the Python standard library.

From the repository root:

```sh
python3 scripts/validate_plain_fold_j3l10.py
python3 -m unittest discover -s scripts -p 'test_plain_fold_j3l10.py' -v
```
