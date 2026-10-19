# Plain-involution (J,L) = (4,12) catalogue

This directory holds four folded codes, one per (n,k), at P = 31, 41, 61
and 83. [CATALOGUE.md](CATALOGUE.md) lists their parameters and
[catalogue.json](catalogue.json) indexes them.

## Files

- `parents/<id>.cpm`: parent CPM matrix.
- `instances/<id>.json`: folded Pauli checks, independent check indices, the
  plain involution, the folding coordinates and the code parameters.
- `distance/<id>.json`: distance summary with parent and folded logical
  witnesses and SHA-256 digests of the external search outputs.
- `catalogue.json`: index of the four codes.
- `SHA256SUMS`: digests of the JSON and CPM files.

A distance summary applies only to the matrix and folding map it names.

## Coordinates and checks

Parent coordinates are zero-based: `q = 12*t + block`. CPM row (i,t) meets
column `((t-E[i,block]) mod P)*12 + block`. The `sigma` and `B` recorded in
each instance define the involution

```text
pi(t,block) = (t - B[sigma[block]], sigma[block]) modulo P.
```

Folded site `i` pairs `fold_representatives[i]` with `fold_partners[i]`. The
representatives are the parent coordinates in blocks 0 to 5, in increasing
order (`q = 12*t + b` with `b < 6`), and pi sends each of them to a block from
6 to 11. This differs from the `q < pi(q)` rule of the other families. On each
site, the bit at the representative carries X and the bit at its partner
carries Z. Keep this order when moving checks or witnesses between the parent
and the fold. An X and a Z on the same site form a Y, which counts as one site
in the weight.

Every parent check has weight 12, and every parent column has degree 4 in each
CSS sector. Every folded generator has Pauli weight 12.

Assign consistent signs to the independent Hermitian generators and derive the
signs of redundant generators from their products. The mixed-Pauli form does not
by itself show that a code is inequivalent to every CSS code under local Cliffords.

## Distance status

Each summary gives `lower_bound` and `upper_bound` for the fold and for the
parent. `status` is `exact` when they agree and `bounded` otherwise. Upper
bounds come from the logical witnesses in the file. `lower_bound_method` says
where the folded lower bound comes from:

- `direct_completed_folded_exclusion`: a completed exhaustive search on the fold.
- `ceil(parent_lower_bound/2)`: inherited from the parent lower bound.

The parents at P31, P41 and P83 have exact distances.
The P61 parent has even distance and bounds 22–24, so its distance is 22 or 24.
The P31 fold has exact distance 15. No folded distance is assumed to be even.

Each code is one representative of its (n,k), and the selection does not claim
optimality.

## Validation

From the repository root:

```sh
python3 scripts/validate_plain_fold_j4l12.py
python3 -m unittest discover -s scripts -p 'test_plain_fold_j4l12.py' -v
```

The validator rebuilds each code from its CPM and involution. It checks:

- ranks, and commutation of the parent and folded checks;
- the strict pair partition and the absence of same-side four-cycles;
- that the involution has no fixed points, commutes with translation and
  exchanges the two parent check sets;
- the logical witnesses against the stated upper bounds;
- checksums and agreement between the summaries and the catalogues;
- that every file in `parents/`, `instances/` and `distance/` belongs to a
  catalogued code.

It does not repeat the exhaustive searches behind the lower bounds. The search
outputs are kept outside Git, and each summary identifies them only by digest.
A timeout or a failed witness search never gives a lower bound.
