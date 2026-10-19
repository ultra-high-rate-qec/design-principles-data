# J3L8 plain-involution folds

This directory holds 16 folded codes from `(J,L)=(3,8)` parents: P13 and
fifteen primes from P31 to P113. All parent and folded distances are exact.
The [parameter table](CATALOGUE.md) lists them with links to each file.
Every supplied folded check has Pauli weight at most 8.

Code IDs are labels only. Matching parameters do not identify a matrix or an
involution. The P13 parent CPM is the exponent
table used by its distance search. Substituting an equivalent exponent table
would require transforming the fold and witness coordinates as well.

## Files

- `catalogue.json`: parameters, distance status, file references and hashes.
  `source_status` gives the SHA-256 of the status file of the search over the
  fifteen primes, and `supplementary_sources` gives that of the P13
  certificate.
- `instances/<id>.json`: the folded checks, the fold pairing and the
  coordinate conventions.
- `parents/<id>.cpm`: parent CPM definition.
- `distance/<id>.json`: matching lower and upper bounds, parent and folded
  logical witnesses, and references to the search outputs.
- `SHA256SUMS`: hashes of every JSON and CPM data file in this directory.

Each reference in a distance record names a file under `evidence/` by path and
SHA-256 and embeds a `summary` of it. The summaries cover the following.

- P31 to P113: parent and folded exclusions and their provenance.
- P103: the heuristic witness record.
- P13: the folded exclusion, the weight-seven shell and the symmetry
  certificate.
- P97, P109 and P113: the `plain-folded-prefix-exclusion-bundle-v1` index
  with its two coverage partitions. Its 270 shard receipts and results are
  represented by `shards_summary`, which holds their count, a digest of the
  shard identities in order, a digest of the result hashes and the completion
  flags.

Each `provenance` summary identifies its inputs, solver sources and
validator by SHA-256 only. In the P13 provenance, each source has a
`normalization` field that names what the file under `evidence/` omits (the
solver build and run commands, or the provenance block). It gives the SHA-256
of that file (`archived_sha256`) and of the unnormalized output (`sha256`).

## Coordinates and symmetry

The check format, sign convention and fold map are described in the
[family README](../README.md#conventions), with `L = 8`.

The validator reconstructs the fixed-point-free involution and checks that it
commutes with translation and interchanges the parent check spaces. A separate
reflection, stored as `verification_symmetry.reflection_eta`, reduces the
folded distance search to six Pauli action roots. This reflection is different
from the folding involution. The P13 and P53 exclusions cover all twelve
translation roots without using it.

## Distance evidence

Each distance `d` has a completed exhaustive exclusion through `d-1` and a
separately checked nontrivial logical of weight `d`. For P31 to P113, the
folded exclusions use the exact parent distance, and the completed parent
exclusions and parent witnesses are included. Each provenance summary records
the result of the import check on the search outputs (`import_validation`:
`passed`).

### P13

The folded exclusion covers every weight through 6 without parent distance
pruning. Its `parent_distance=1` is the trivial floor for a nonzero word. The
twelve translation roots cover all 156 physical Pauli actions. The weight-seven
witnesses expand to a census of 156 words, which matches a full-root
enumeration.

An explicit parent word of weight 8 folds to a nontrivial logical of weight 7,
so the folded distance is 7. The parent distance follows from this. Folding
does not increase weight, so the parent X distance is at least 7. The all-ones
vector lies in the parent Z check span, so every X normalizer word has even
weight, which raises the floor to 8. The weight-eight parent witness attains
it, and the involution gives the same distance in Z. The argument is not
circular because the folded exclusion did not use parent distance 8.

### P103

The exhaustive search excludes all folded weights through 16. A
detector-constrained BP-OSD search found a nontrivial logical of weight 17.
Its parent support has weight 20 with three doubly occupied fold pairs, which
gives folded Pauli weight 17. This witness supplies only the upper bound.

### P97, P109 and P113

The exact parent distances are 20, 18 and 20. A folded logical of weight at
most 17 must therefore contain Y, since without a doubly occupied fold pair
its parent lift would have the same weight, below the parent distance.

Translation and the reflection reduce the Y actions to two classes,
represented by roots 2 and 5. The Y-first class order `250134` assigns each
candidate to one root class. Deterministic search tree prefixes partition the
remaining work into 270 pieces per code, 180 for root 2 and 90 for root 5. All
810 pieces completed without a logical of weight at most 17, so each distance
is at least 18. The checked weight-18 witnesses make all three distances
exact.

## Validation

The validator reconstructs and checks:

- the physical matrices, ranks and commutation;
- the involution and the translation and reflection symmetries;
- root and prefix coverage;
- the logical witnesses.

It also checks the exclusion summaries and their provenance for consistency.
It does not rerun the distance searches. The [family README](../README.md#distances-and-validation)
states what this leaves unverified.

From the repository root:

```sh
python3 scripts/validate_plain_fold_j3l8.py
python3 -m unittest discover -s scripts -p 'test_plain_fold_j3l8.py' -v
```
