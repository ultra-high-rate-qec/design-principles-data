# CPM pair-partition instances

`paper_catalogue.csv` has one row per code reported in the paper. Each row gives
the parameters `n`, `k` and `paper_distance`, the check weights `J` and `L`,
the circulant size `P`, the Tanner-graph girth and the `.cpm` file under
`instances/`. `SHA256SUMS` lists the hash of each file.

[`distance/`](distance/README.md) holds distance evidence for six frontier
codes outside the paper catalogue, for the catalogue codes `[[372,130,18]]` and
`[[876,298,22]]`, and for the three (4,12) interval records.

Every `paper_distance` is the exact minimum distance of the code.

The record
[`distance/qc_372_130_18.json`](distance/qc_372_130_18.json)
stores two weight-18 logicals of `[[372,130,18]]` and the hash of its
lower-bound evidence. A `[[372,130,16]]` code with the same J, L and P is the
parent of the `[[186,65]]` folds, in
`codes/plain_fold/j4l12/parents/plain412_original_p31.cpm`.

The `[[110,8,12]]` parameters have three variants, A, B and C. Variant A is the
row with `primary = true`.

## File format

A `.cpm` file is plain text:

```text
CPM_CSS_V1
<name> <P> <L> <J_X> <J_Z>
<J_X rows of L integers: the X exponent array E>
<J_Z rows of L integers: the Z exponent array D>
```

`<name>` is an identifier and does not affect the code. Every file here has
`J_X = J_Z = J`, and each exponent lies in `0..P-1`.

Every validator in this repository reads a `.cpm` file as a whitespace-separated
token stream: `CPM_CSS_V1`, the name, `P`, `L`, `J_X`, `J_Z`, then the `J_X*L`
exponents of E and the `J_Z*L` exponents of D in row-major order. Some files
elsewhere break lines differently. The files in `codes/plain_fold/j4l10/parents/`
put the name on its own line, and
`codes/plain_fold/j3l8/parents/j3l8_p13_00382.cpm` puts the header on line 1 and
all exponents on line 2. The token stream is the same.

## Building the check matrices

`H_X` has `J*P` rows and `n = L*P` columns. Its row `(i,t)`, for `i` in
`0..J-1` and `t` in `0..P-1`, is row number `i*P + t`. That row has a one in
column

```text
((t - E[i][b]) mod P) * L + b
```

for each block `b` in `0..L-1`, and zeros elsewhere. `H_Z` is built from `D`
in the same way.

X and Z must use the same shift direction. With `(t - E)` for one array and
`(t + D)` for the other, the checks of every code in this directory fail to
commute. Replacing `-` by `+` in both, or ordering columns block by block,
permutes the qubits and gives an equivalent code with the same `n`, `k` and
distance.

The code is the CSS code with X checks `H_X` and Z checks `H_Z`. Its
parameters are

```text
n = L*P
k = n - rank(H_X) - rank(H_Z)      (ranks over GF(2))
```

Both matrices contain redundant rows, so `k` must be computed from the ranks
and not from the row count.

## Girth

`girth` is the length of the shortest cycle in the Tanner graph of `H_X`, and
also of `H_Z`; the two are equal for every code here. In exponent terms, a
cycle of length `2m` is a closed walk with rows `i_0, ..., i_{m-1}` and blocks
`b_0, ..., b_{m-1}`, where consecutive rows differ and consecutive blocks differ,
such that

```text
sum over j of ( E[i_j][b_j] - E[i_{j+1}][b_j] ) = 0 mod P      (indices mod m)
```

## Validation

`make validate` rebuilds `H_X` and `H_Z` for every row by the rules above. It
checks that the checks commute and that `n`, `k` and `girth` match the
catalogue. It does not check distances.
