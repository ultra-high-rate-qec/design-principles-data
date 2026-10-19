# Plain-involution folds

Each code here is a mixed-Pauli code obtained by folding a parent CSS code,
defined by a CPM exponent table, with a fixed-point-free plain involution.
The directory holds 78 realizations in four `(J,L)` families. Of these, 52
have exact folded distances and 26 have verified intervals. Both J3 families
contain only exact distances.

| Parent family (J,L) | Exact folded | Bounded folded | Selected entries | Catalogue |
|---|---:|---:|---:|---|
| (3,8) | 16 | 0 | 16 | [Parameter table](j3l8/CATALOGUE.md) · [README](j3l8/README.md) · [JSON](j3l8/catalogue.json) |
| (3,10) | 25 | 0 | 16 | [Parameter table](j3l10/CATALOGUE.md) · [README](j3l10/README.md) · [JSON](j3l10/catalogue.json) |
| (4,10) | 10 | 23 | 25 | [Parameter table](j4l10/CATALOGUE.md) · [README](j4l10/README.md) · [JSON](j4l10/catalogue.json) |
| (4,12) | 1 | 3 | 4 | [Parameter table](j4l12/CATALOGUE.md) · [README](j4l12/README.md) · [JSON](j4l12/catalogue.json) |

Entries are selected within each family, and the table does not rank
families of different check weight against each other. Realization counts do
not establish inequivalence, and selection makes no claim of global
optimality. Equal `(n,k)` does not identify a code matrix: the (3,10) family
has two `[[500,202]]` realizations with distance 14 and one with distance 8.

## Files

- `catalogue.json`: combined index (schema `plain-folded-pp-family-index-v2`).
  It labels each code with its family, gives the counts in the table above
  and references the four family catalogues. Its paths are relative to this
  directory.
- `SHA256SUMS`: hashes of the shared JSON and CPM files of all four families
  and the combined index. Each family directory also has its own manifest.
- `j3l8/`: 16 exact folds with P from 13 to 113.
- `j3l10/`: 25 exact realizations, forming 16 selected `(n,k)` entries and
  nine alternatives.
- `j4l10/`: 33 realizations, with one main row per P (26 rows) and seven
  alternatives. Parent and folded distances are recorded separately.
- `j4l12/`: four realizations at P31, P41, P61 and P83. Three of the parents
  and one folded code have exact distances.

References inside a family catalogue are relative to that family's directory.
Use the catalogue references rather than hard-coded paths. The (4,10) family
also carries distance records for 19 of its CSS parents; see
[j4l10/PARENTS.md](j4l10/PARENTS.md).

## Conventions

All four families use the following conventions.

- Each check has two zero-based lists, `x` and `z`, on the folded qubits.
  Their intersection denotes Y, so the Pauli weight of a check is
  `len(set(x) | set(z))`.
- The supplied checks are a generating set that includes redundant rows.
  `independent_check_indices` selects a rank-sized independent subset.
- For a signed stabilizer group, give the independent Hermitian generators
  positive signs and derive the signs of redundant rows from their products.
  The distance and commutation results depend only on binary supports.
- "Non-CSS" describes the supplied mixed-Pauli checks. It does not certify
  inequivalence to every CSS code under local Clifford transformations.

Parent coordinates are `q = t*L + block`. CPM row `(i,t)` has a one in column
`((t-E[i,block]) mod P)*L + block`. The stored `sigma` and `B` define the
involution

```text
pi(t,block) = (t - B[sigma[block]], sigma[block]) modulo P.
```

Each folded qubit pairs a parent coordinate from `fold_representatives` with
its partner `pi(q)` from `fold_partners`. The parent bit on the representative
becomes the X part and the bit on the partner becomes the Z part. In J3L8,
J3L10 and J4L10 the representatives are the smaller element of each pair,
`q < pi(q)`. J4L12 uses its own stored order, described in its
[README](j4l12/README.md).

The folded checks are the folds of the parent X rows, those built from E. Stored
check `i*P + t` is the fold of X row `(i,t)`: its `x` list holds the sites whose
representative lies in that row, and its `z` list the sites whose partner does.
Folding the D rows instead gives the X/Z-swapped code, which has the same
parameters but different supports, and the stored witnesses do not apply to it.

## Distances and validation

An exact distance `d` has a completed exhaustive exclusion through `d-1` and
a checked nontrivial logical witness of weight `d`. A bounded entry records
its lower and upper bounds separately. Some folded lower bounds are inherited
from the parent distance D as ceil(D/2), without a direct folded exclusion.

The portable validators reconstruct the matrices and folding maps, then check
the code algebra and the logical witnesses. For J3L8 and J3L10 they also check
the coverage and provenance summaries embedded in each distance record. For
J4L10 and J4L12 they check the audit summaries against the catalogue and the
checksums.

No validator reruns a distance search. The lower bounds rely on the
correctness of the search implementations, and the completion records are not
formal SAT/DRAT proof traces. The complete search evidence is kept outside
this repository.

From the repository root:

```sh
python3 scripts/validate_plain_fold_families.py
python3 -m unittest discover -s scripts -p 'test_plain_fold*.py' -v
make validate
```
