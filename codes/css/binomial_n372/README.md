# Binomial pair-partition instances at n = 372

Two CSS pair-partition codes at blocklength 372 with column weight 4, row weight
12, girth 6 and distance 18. Each protograph cell holds two group elements, so a
lifted block is a sum of two permutation matrices. The `CPM_CSS_V1` format in
[`../cpm_pp`](../cpm_pp/README.md) stores one exponent per cell and cannot hold
them, which is why they have their own folder and format.

| instance | n | k | terms/cell | group | distance |
|---|---|---|---|---|---|
| `ppbinom_n372_k128_a` | 372 | 128 | 2 | Z_2 x Z_31 | 18 |
| `ppbinom_n372_k128_b` | 372 | 128 | 2 | Z_2 x Z_31 | 18 |

A monomial code with the same n and distance, `[[372,130,18]]`, has one term per
cell and is in the CPM-PP catalogue as
[`../cpm_pp/instances/qc_372_130_18.cpm`](../cpm_pp/instances/qc_372_130_18.cpm).

## Construction

Both instances use a 2x6 protograph over Z_2 x Z_31 with two terms per cell,
giving n = 6 * 62 = 372. A cell containing group element `g` lifts to the sum of
the permutation matrices of `h -> h - g` over its terms. Reversing the sign gives
a permutation-equivalent code that passes every structural check, but its matrices
differ from the ones generated here. Each term has one coordinate per factor of
the group.

`H_X` is lifted from `e_terms` and `H_Z` from `d_terms`. Column `j*62 + index(g)`
belongs to block column `j` and group element `g`, with `index((a,b)) = 31a + b`.

## Distance

- Upper bound. Each instance file stores a weight-18 X logical
  (`x_logical_support`, in the kernel of `H_Z` and outside the row space of `H_X`)
  and a weight-18 Z logical (`z_logical_support`, the same with the roles swapped).
- Equal X and Z distances. `xz_swap` defines the column permutation
  `(g, j) -> (offsets[j] - g, sigma[j])`, which maps the row space of `H_X` onto the
  row space of `H_Z` and back. The offsets are zero and `sigma` is the
  construction's column involution.
- Lower bound. An exhaustive search found no X logical of weight at most 17 for
  `_a`. For `_b` it found none of weight at most 16, and every X logical of `_b`
  has even weight, so weight 17 is ruled out too. The search used a CSS anchor
  solver that reads cells with more than one term. The swap carries the result to
  Z. Each instance records the solver source hash and the hash of the evidence
  bundle. Neither the solver nor the evidence is in this repository.

## Even-distance parity

Summing all 62 rows of one block-row gives each column a count equal to the
number of terms per cell, mod 2. With two terms the count is even, so this sum
does not put the all-ones vector in the stabilizer row space. Another row
combination can: `_b` has the all-ones vector in both row spaces and `_a` does
not. The `all_ones_in_rowspace_hx` and `all_ones_in_rowspace_hz` fields are
measured for each instance.

## Files

- `instances/*.json`: one definition per instance. `e_terms` and `d_terms` are
  per-cell lists of group elements. Each file also has the parity flags and the
  `distance` record described above.
- `catalogue.csv`: one row per instance.
- `validate_instances.py`: rebuilds each code with numpy and checks its parameters,
  degree profile, CSS orthogonality, girth, parity flags, both logical witnesses
  and the swap. It does not replay the lower-bound search.
- `SHA256SUMS`: hashes of the files in this directory.

From the repository root:

```sh
python3 codes/css/binomial_n372/validate_instances.py
```
