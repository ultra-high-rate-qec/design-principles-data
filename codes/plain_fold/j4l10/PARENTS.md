# CSS parent distances in the (4,10) plain-involution family

[parent_catalogue.json](parent_catalogue.json) indexes 19 parent CSS codes from the
(4,10) pair-partition search with a plain involution, each with a distance record in
`parent_distance/`:

- 15 selected scaled parents, one per period P, with 14 exact distances and one
  interval;
- 4 seed matrices at P = 22, each exactly `[[220,50,12]]` and labelled
  `earlier_seed`. They are not claimed to be inequivalent.

The parent `.cpm` files and their `*_audit.json` involution data are in `parents/`,
shared with the folds. Fifteen of the 19 parents are also fold parents in
[catalogue.json](catalogue.json): every selected parent except P26, and the P22 seed
`c0`. The family catalogue ([CATALOGUE.md](CATALOGUE.md)) also has other parents with
the same n and k as entries here, such as `[[340,74,20]]` and `[[480,102,20]]`; those
are different matrices. Neither set is claimed to be distance optimal.

## Selected scaled parents

| P | Parent n,k | Distance | Status |
|---:|---|---|---|
| 26 | 260,58 | 14 | exact |
| 30 | 300,66 | 16 | exact |
| 34 | 340,74 | 16 | exact |
| 38 | 380,82 | 16 | exact |
| 42 | 420,90 | 16 | exact |
| 46 | 460,98 | 16 | exact |
| 58 | 580,122 | 20 | exact |
| 62 | 620,130 | 20 | exact |
| 66 | 660,138 | 16 | exact |
| 70 | 700,146 | 20 | exact |
| 74 | 740,154 | 18–20 | bounded |
| 78 | 780,162 | 20 | exact |
| 82 | 820,170 | 20 | exact |
| 86 | 860,178 | 20 | exact |
| 94 | 940,194 | 20 | exact |

Each period above 22 has one selected matrix; the unselected alternative is not
included.

For P74, exclusion is complete through effective weight 16, which gives d >= 18, and
a weight-20 logical gives d <= 20. At requested cutoff 19 (effective weight 18),
roots 4 through 9 are excluded and roots 0 through 3 timed out. The partial coverage
is recorded under `unfinished_next_cutoff` and does not raise the lower bound.

## Construction

All 19 parents share these properties:

- n = 10P and k = 2P + 6.
- Checks have weight 10, and each CSS sector has column weight 4.
- The X and Z checks commute, and neither Tanner graph has a four-cycle.
- A fixed-point-free physical involution exchanges the X and Z check spaces and
  commutes with translation.
- Every mixed-difference multiplicity is even. There are 15 cells with profile
  `(2,2,2,2,2)` and one cell with profile `(2,4,4)`.

The multiplicity-4 values can be paired in more than one way. This is the relaxed
even-multiplicity subclass of the pair partition, in which a mixed value can occur
more than twice. Every period in the scaled set is even and square-free.

## Coordinates and folding

Parent coordinates are `q = t*10 + block`. Row `(i,t)` of the X matrix has its entry
at `((t - E[i,block]) mod P)*10 + block`, and the Z matrix uses D in the same way.
The audit files in `parents/` give `sigma` and `B`, which define

```
pi(t,block) = (t - B[sigma[block]], sigma[block]) modulo P.
```

To fold, take the representatives `q < pi(q)` in increasing order. The parent bit on
`q` becomes X and the bit on `pi(q)` becomes Z at that folded site. A site with both
bits set is Y and has weight one. The fold has n = 5P and k = P + 3. The folded
checks are the folds of the X rows, in the order `i*P + t`.

The `.cpm` files put the name on its own line; see the token layout in
[`codes/css/cpm_pp/README.md`](../../css/cpm_pp/README.md). The validator reads them as
whitespace tokens and requires the name to equal the record `id`.

Each record's `plain_fold` field gives the fold's n and k, a lower bound equal to half
the parent distance, and a folded upper witness. No folded distance is claimed exact.

## Comparison with the (3,8) catalogue

`parent_comparison/reference_parameters.json` lists the parameters of the exact (3,8)
plain-involution parents and folds in [the (3,8) family](../j3l8/README.md). Each
record compares its parent and fold against these codes in
`comparison_to_saved_j3l8_parents` and `comparison_to_saved_j3l8_folds`.

A code is dominated when a (3,8) code has n no larger, k no smaller, and distance no
smaller than the (4,10) code's verified upper bound. The (4,10) checks have weight 10
and the (3,8) checks have weight 8. Some nearby parents:

| (4,10) parent | (3,8) parent | Comparison |
|---|---|---|
| [[300,66,16]] | [[296,78,12]] | d is 4 higher, k is 12 lower |
| [[580,122,20]] | [[584,150,16]] | d is 4 higher, k is 28 lower |
| [[780,162,20]] | [[776,198,20]] | dominated |
| [[940,194,20]] | [[776,198,20]] | dominated |

For the folds, the last column is the smallest folded distance that avoids
domination by the (3,8) folds. A fold is already dominated when that value exceeds its
upper bound.

| P | Fold n,k | Fold upper bound | Distance needed | Dominating (3,8) fold |
|---:|---|---:|---:|---|
| 26 | 130,29 | 12 | 12 | |
| 30 | 150,33 | 12 | 13 | [[148,39,12]] |
| 34 | 170,37 | 12 | 13 | [[148,39,12]] |
| 38 | 190,41 | 14 | 13 | |
| 42 | 210,45 | 16 | 13 | |
| 46 | 230,49 | 14 | 13 | |
| 58 | 290,61 | 18 | 15 | |
| 62 | 310,65 | 18 | 15 | |
| 66 | 330,69 | 12 | 16 | [[268,69,14]] |
| 70 | 350,73 | 18 | 16 | |
| 74 | 370,77 | 18 | 16 | |
| 78 | 390,81 | 18 | 19 | [[388,99,18]] |
| 82 | 410,85 | 18 | 19 | [[388,99,18]] |
| 86 | 430,89 | 18 | 19 | [[388,99,18]] |
| 94 | 470,97 | 18 | 19 | [[388,99,18]] |

These comparisons use only the finite reference catalogue.

## Distance evidence

An exact parent distance combines an X-normalizer word of the reported weight with a
complete exhaustive exclusion below that weight. The involution carries the result to
the Z sector. An all-ones combination of check rows shows that every X-normalizer
word has even weight, so a requested odd cutoff `d-1` is the same as effective cutoff
`d-2`.

Translation reduces the search to ten base-column roots. An exclusion must cover all
ten roots exactly once, either in one all-root result or in ten single-root results.

The exclusion outputs are not in this repository. Each record names every
exclusion it uses by path and SHA-256 and embeds a summary with the fields the
validator checks: instance, cutoff, root range and completion.

## Files

- [parent_catalogue.json](parent_catalogue.json): index of all 19 parents.
- `parents/`: the CPM files and, in `*_audit.json`, the involution data.
- `parent_distance/`: one record per parent with its distance evidence,
  `plain_fold` data and comparison fields.
- `parent_comparison/`: the (3,8) reference parameters described above.
- `verification_sources/`: C++ sources of the exhaustive parent solver. Its
  `manifest.json` gives the compiler, flags and the solver binary's SHA-256. No
  executable is included.
- `SHA256SUMS`: hashes of every shared JSON and CPM file in the family.
- [`scripts/validate_plain_fold_j4l10_parents.py`](../../../scripts/validate_plain_fold_j4l10_parents.py):
  validator using only the Python standard library, with unit tests in
  `scripts/test_plain_fold_j4l10_parents.py`.

## Validation

The validator reconstructs both check matrices and checks:

- ranks, check weights, the involution and translation;
- the mixed multiplicities and the even-weight certificate;
- the logical witnesses;
- that each exclusion summary has the right instance, cutoff and completion, and
  that the summaries cover all ten roots exactly once;
- that every shared file matches `SHA256SUMS` and every reference between shared
  files matches its SHA-256.

It does not rerun the exclusions. The lower bounds rely on the correctness of the
exhaustive search program, and the records are not SAT or DRAT proof traces.

`make validate` runs it. From the repository root:

```sh
python3 scripts/validate_plain_fold_j4l10_parents.py
python3 -m unittest discover -s scripts -p 'test_plain_fold_j4l10_parents.py'
```
