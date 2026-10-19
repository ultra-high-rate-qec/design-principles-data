# Halved ZSZ-LP codes

The two instances of the paper's table of halved rate-1/5 five-block codes, in the
appendix on symplectic halving of balanced product codes. The parents are ZSZ-LP
(mitten) codes over a metacyclic group, and each fold halves n and k.

| | instance I | instance II |
|---|---|---|
| group | `Z_4 ⋊_3 Z_16` | `Z_22 ⋊_9 Z_5` |
| parent | `[[320,64,<=12]]`, girth 6 | `[[550,110,<=18]]`, girth 4 |
| fold | `[[160,32,<=11]]` | `[[275,55,<=14]]` |
| fold check weight | 9 | 7 to 9 |
| Y positions | 0 of 1152 | 12 of 1968 |

Every distance is an upper bound from an explicit logical. No lower bound is claimed.
The instance I parent has a weight-12 logical, so it is a different code from the
`[[320,64,14]]` ZSZ-LP code of Hong 2026 (`zsz_320_64_14` in
[`data/comparison/code_families.csv`](../../../data/comparison/code_families.csv)).

## Files

- [instances.json](instances.json): each instance's group, seeds `a1, a2`, derived seeds
  `b1, b2`, automorphism `phi`, admissible twists, the twist used, the table's parent
  and fold parameters, one parent logical and one fold logical. Its `conventions` field
  gives the indexing, the matrices, the involution and the fold.
- [verify.py](verify.py): rebuilds both instances and checks the table.

## Construction

The group is `<x, y | x^l1 = y^l2 = 1, y x y^-1 = x^q>`, and the pair `[i, j]` is the
element `x^i y^j`, with index `i + l1*j`. With `A = L[a1]`, `B = L[a2]`, `C = R[b1]`,
`D = R[b2]`,

```text
HX = [ A  0  B  0  C^T ]     HZ = [ C  D  0  0  A^T ]
     [ 0  A  0  B  D^T ]          [ 0  0  C  D  B^T ]
```

and qubit `(block, g)` has index `block*l + g`. The seeds satisfy `b = phi(antipode(a))`.
The involution is `pi(block, g) = (s(block), z phi(g^-1))` with `s = [0, 2, 1, 3, 4]`.
It is fixed-point free because the twist `z` is central, fixed by `phi` and not of the
form `g phi(g)`. Folded site `i` pairs the `i`-th smallest `q` with `q < pi(q)` with
`pi(q)`. The folded checks are the rows of `HX`, with the representative column as X
and the partner column as Z.

## Verification

From the repository root:

```sh
python3 codes/group_algebra/zsz_lp_fold/verify.py
```

For each instance the script checks:

- that `phi` is an involutive automorphism and that `b1` and `b2` follow from it;
- the centre order and the list of admissible twists;
- commutation, n, k, check weight and the Tanner-graph girth of the parent;
- that `pi` is a fixed-point-free involution carrying each row of `HX` to a row of `HZ`;
- commutation, n, k, check weights, qubit degrees and the Y count of the fold;
- that the parent logical is a nontrivial logical of the stated weight and that `pi`
  carries it to one of the other type;
- that the fold logical is a nontrivial logical of the stated weight.

`make validate` runs it, and `scripts/test_zsz_lp_fold.py` tests it.
