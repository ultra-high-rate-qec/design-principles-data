# CPM-PP distance evidence

Distance evidence for six CPM-PP codes on the paper's distance frontier that are
outside the paper catalogue, for the catalogue codes `[[372,130,18]]` and
`[[876,298,22]]`, and for the three (4,12) interval records, which include
`[[876,298,22]]`.
[`data/cpm_pp_frontier/exact_supplement.json`](../../../../data/cpm_pp_frontier/exact_supplement.json)
points at these files. `SHA256SUMS` lists every file here.

- `intervals/`: the interval records for three (J, L) = (4, 12) codes in
  `intervals.json`, with their permanent vectors in `permanent/` and the
  weight-22 witness that makes `[[876,298]]` exact in `exact_witnesses/`.
  - The `[[876,298,22]]` definition is
    [`../instances/qc_876_298_22.cpm`](../instances/qc_876_298_22.cpm),
    matched by its SHA-256.
  - The `[[948,322]]` definition is `intervals/qc_948_322.cpm`, from the public
    CPM-PP record `qc_948_322_ge22`; its SHA-256 equals the record's
    `candidate_sha256`.
  - The `[[1068,362]]` definition is
    [`decoding/code_capacity/inputs/cpm/qc_1068_362.cpm`](../../../../decoding/code_capacity/inputs/cpm/qc_1068_362.cpm).
- `constructions/<instance>/`: one folder for each of the six codes outside
  the paper catalogue, described in the next section.
- `qc_372_130_18.json`: both weight-18 logicals of `[[372,130,18]]`, the X/Z
  swap permutation and the hash of the lower-bound evidence. Its definition is
  [`../instances/qc_372_130_18.cpm`](../instances/qc_372_130_18.cpm). On the
  (4, 12) frontier it dominates `[[444,154,18]]`.

## Construction folders

The three (3, 8) folders, `j3_l8_p13_sample2944`, `j3_l8_p22_sample121472` and
`j3_l8_p45_sample26368`, hold the full distance evidence for `d` = 8, 10 and 14.
On each side, `X_through{d-2}.json` and `Z_through{d-2}.json` are completed
exclusions (`complete` true, `found` false), and `X_through{d}.json` and
`Z_through{d}.json` hold weight-`d` witnesses. The records report an
even-weight kernel (`kernel_even_weight` true), so the exclusion through `d-2`
and a weight-`d` witness give distance `d`.

The (4, 14) and (4, 16) folders, `j4_l14_p23_sample41`, `j4_l14_p29_sample48`
and `j4_l16_p37_sample49`, hold only witness screens. A screen file,
`X_screen_through{d}.json` or `Z_screen_through{d}.json`, records a search
through weight `d` that found a weight-`d` logical (`found` true, `complete`
false). It supplies the witness and certifies no exclusion. The
exclusions behind the exact distances of these three codes are not in this
repository.

Every search record, exclusion or screen, has schema
`cpm-distance-certificate-v1`. It gives the side, the weight limit, the
completed search roots, `complete`, `found`, the witness if one was found,
and search statistics. The other files are as follows.

- `candidate.cpm`: the code, in the format of [`../README.md`](../README.md).
- `construction.json`: the pair-partition construction. It records `J`, `L`,
  `P`, `n`, `k`, the distance (`d`, or `target_d` in the P45 and (4, 14) and
  (4, 16) folders), the sample index, the pair partitions `M`, the exponent
  arrays `E` and `D`, and the ranks and girths of `H_X` and `H_Z`. Its `E` and
  `D` equal the arrays in `candidate.cpm`. The P13 and P22 records add
  `distance_evidence`, which names the exclusion and witness files. The other
  four add `screen_results`; the per-root screen files that the P45 record
  names are not in this repository.
- `parameter_audit.json` (P13) and `binary_parameter_audit.json` (P45): ranks
  of `H_X` and `H_Z`, `k`, CSS orthogonality and whether the all-ones vector
  lies in each row space, computed from `candidate.cpm`, whose SHA-256 they
  record.
- `parameter_audit.json` (P45) and `independent_verification/construction_audit.json`
  (P22): a check of the construction against `construction.json`. It verifies
  the pair partitions and paired difference equations, confirms that
  `candidate.cpm` matches `E` and `D`, and records CSS orthogonality, ranks,
  `k` and the row and column weight histograms.
- `independent_*_through*.json` (P45) and
  `independent_verification/*_single_thread.json` (P22): second runs of the
  same exclusion and witness searches. Their exclusion results match the main
  records, and the witness runs may return a different weight-`d` logical.

## Witness conventions

Every `support` list gives 0-based qubit indices in the column order of
[`../README.md`](../README.md): the qubit in block `b` at circulant position `t`
has index `t*L + b`. The code is the one that README builds from the `.cpm` in
the same folder, or, in `intervals/`, from the `.cpm` whose SHA-256 is the
record's `candidate_sha256`.

A record with `side` `X` is an X-type logical: `H_Z v = 0` and `v` is not in the
row space of `H_X`, where `H_X` comes from the first exponent array `E` and
`H_Z` from `D`. A `side` `Z` record exchanges the two. The `X` or `Z` in a file
name such as `X_through12.json` means the same.

In `intervals/permanent/`, `polynomial_supports[b]` lists the positions `t`
used in block `b`, and `support` is the same vector in `t*L + b` indices.

## What validation covers

`make validate` checks every stored logical against its code: the `[[876,298]]`
weight-22 witness, both permanent vectors of the three interval records (and
that the lighter one is the upper end of each unresolved interval), every
witness in `constructions/`, including those of the second runs, and both
logicals and the swap of `[[372,130,18]]`. It also checks that each supplement
record's witness hashes name such a witness at the recorded distance. It does
not rerun the exhaustive lower-bound searches behind the exact values.
