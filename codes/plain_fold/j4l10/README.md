# Plain-involution (J,L) = (4,10) catalogue

This directory holds 33 folded codes built from (J,L) = (4,10) CPM parents. Ten
have exact folded distances and 23 have distance intervals.

- [CATALOGUE.md](CATALOGUE.md) lists one code per circulant size P (26 rows).
- [ALTERNATIVES.md](ALTERNATIVES.md) lists the other 7 codes.
- [catalogue.json](catalogue.json) indexes all 33 codes.

## Files

- `parents/<id>.cpm`: parent CPM matrix.
- `instances/<id>.json`: folded Pauli checks, independent check indices, the
  plain involution, the ordered folding coordinates and the code parameters.
- `distance/<id>.json`: distance summary with parent and folded logical
  witnesses and SHA-256 digests of the external search outputs.
- `catalogue.json`: index with parameters, bounds, `selected` flag and file digests.
- `SHA256SUMS`: digests of the JSON and CPM files.
- [PARENTS.md](PARENTS.md) describes the parent distance data:
  `parent_catalogue.json`, `parent_distance/`, `parent_comparison/` and the
  involution data in `parents/*_audit.json`.
- `verification_sources/`: C++ source of the exhaustive solver used for the
  parent exclusion records. Its `manifest.json` lists the source hashes, the
  compiler and the flags.

## Coordinates and checks

Parent coordinates are zero-based: `q = 10*t + block`. CPM row (i,t) meets
column `((t-E[i,block]) mod P)*10 + block`. The `sigma` and `B` recorded in
each instance define the involution

```text
pi(t,block) = (t - B[sigma[block]], sigma[block]) modulo P.
```

Folded sites are the representatives q < pi(q) in increasing order. On each
site, the bit at q carries X and the bit at pi(q) carries Z. Keep this order
when moving checks or witnesses between the parent and the fold. An X and a Z
on the same site form a Y, which counts as one site in the weight.

Every parent check has weight 10, and every parent column has degree 4 in each
CSS sector. Folded checks have weight 10, except for the P23 code, whose checks
have weight 9. Each instance records three construction properties:

- `strict_pair_partition` and `mixed_multiplicity_profile`: whether the fold
  is a strict pair partition or has mixed even multiplicities, and the counts
  of each multiplicity pattern.
- `no_same_side_four_cycles`: false only for the P23 code.
- `notes`: case remarks. The P22 alternative from voltage seed 14 is locally
  Clifford-equivalent to a CSS code.

Assign consistent signs to the independent Hermitian generators and derive the
signs of redundant generators from their products. The mixed-Pauli form does not
by itself show that a code is inequivalent to every CSS code under local Cliffords.

## Distance status

Each summary gives `lower_bound` and `upper_bound` for the fold and for the
parent. `status` is `exact` when they agree and `bounded` otherwise.
Upper bounds come from the logical witnesses in the file.
`lower_bound_method` says where the folded lower bound comes from:

- `direct_completed_folded_exclusion`: a completed exhaustive search on the fold.
- `ceil(parent_lower_bound/2)`: inherited from the parent lower bound.

The folded exclusions for P18, both P20 codes, the seed-14 P22 code and P23 used
a non-CSS exhaustive search whose source is not in this repository. Their
`folded_exclusion` artifact is the hash of that evidence bundle.

No folded distance is assumed to be even. An interval says only that the
distance lies in that range.

## Selection and repeated P

The `selected` flag marks 25 codes. The main table shows the selected code at
each P and also shows the only P23 code, which is unselected. Selection picks a
representative. It does not claim global optimality or inequivalence, and equal
parameters do not identify a code. The cases with more than one code at a P:

- P26: codes A (`plain_v12_p26_63a94adbdd4c`), B (`plain_v12_p26_ca8db44528c6`)
  and C (`plain_v12_p26_cb6c4dfd1c4c`) have exact parents [[260,58,16]] and
  exact folded distances 13, 12 and 14. C is selected.
- P34: the selected v12 parent is [[340,74,20]] with fold [[170,37,16–18]].
  The v5 matrix at P34 is a different parent with distance 16.
- P48: the selected parent is [[480,102,20]] with fold [[240,51,10–18]]. The
  other P48 matrix has parent interval 16–20.
- P52: A (`plain_v21_p52_4079485120b4`) and B (`plain_v21_p52_26de124cca4f`)
  both have exact parents [[520,110,24]]. A is selected because
  its folded lower bound is 18, against 12 for B. This does not show that the
  two folded distances differ.
- P88: neither the parent (26–32) nor the fold (13–32) is exact.

To compare with reverse-foldable parents, use the
[reverse-foldable parent table](../../reverse_fold/j4l10/PARENTS.md). The
parent distance records in [PARENTS.md](PARENTS.md) are not the comparison set.
Compare at the same (J,L), parent (n,k) and check weights. With intervals
[L_plain, U_plain] and [L_reverse, U_reverse]:

- L_plain >= U_reverse shows the plain parent has at least the reverse
  parent's distance.
- U_plain < L_reverse shows it has smaller distance.
- Any other overlap leaves the comparison open.

A parent comparison says nothing about the folds.

## Validation

From the repository root, using only the Python standard library:

```sh
python3 scripts/validate_plain_fold_j4l10.py
python3 -m unittest discover -s scripts -p 'test_plain_fold_j4l10.py' -v
```

The validator rebuilds each code from its CPM and involution. It checks:

- the involution, commutation and ranks;
- coordinates and check weights;
- the logical witnesses against the stated upper bounds;
- checksums and agreement between the summaries and the catalogue.

It does not repeat the exhaustive searches behind the lower bounds. The search
outputs are kept outside Git, and each summary identifies them only by digest.
A timeout or a failed witness search never gives a lower bound.

When updating this family, keep the summary format, update the tables and
`SHA256SUMS`, and refresh the combined index
[`../catalogue.json`](../catalogue.json) and the count table in
[`../README.md`](../README.md).
