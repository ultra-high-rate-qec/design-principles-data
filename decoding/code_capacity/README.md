# Code-capacity decoding

## Inputs

`inputs/` holds four CPM-PP codes, listed in `inputs/catalog.csv`. The
catalogue gives the SHA-256 of each NPZ matrix file in `inputs/codes/` and of
each code's CPM exponent file, and `make validate` checks both. The
`[[1068,362]]` and `[[3684,1234]]` CPM files are in `inputs/cpm/`; the
`[[444,154,18]]` and `[[2230,896,24]]` CPM files are the paper-catalogue files
`qc_444_154_18.cpm` and `qc_2230_896_24_g8.cpm` in
[`codes/css/cpm_pp/instances/`](../../codes/css/cpm_pp/instances/).

| code | N | K | (J, L) | distance |
| --- | --- | --- | --- | --- |
| `qc_444_154_18` | 444 | 154 | (4, 12) | 18, exact |
| `j4_l12_p89_m0_l6` | 1068 | 362 | (4, 12) | 26 <= d <= 84 |
| `qc_2230_896_24` | 2230 | 896 | (3, 10) | 24, exact |
| `j4_l12_p307_a29_v0` | 3684 | 1234 | (4, 12) | d >= 18 |

The three (4, 12) codes form the matched-degree series in the paper figure.
The N = 2230 code is kept as an input but is not part of that series.

Each NPZ file stores `Hx`, built from the X exponent array `E` of the matching
`.cpm` file, and `Hz`, built from the Z exponent array `D`. They follow the
rule in [`codes/css/cpm_pp/README.md`](../../codes/css/cpm_pp/README.md) with the
columns ordered block by block: row `i*P + t` of `Hx` has a one in column
`b*P + ((t - E[i][b]) mod P)` for each block `b`, so NPZ column `b*P + s` is
`.cpm` column `s*L + b`. `make validate` checks the file hashes, not this
correspondence.

The weight-84 upper bound for `j4_l12_p89_m0_l6` comes from the X and Z
logicals in
[`codes/css/cpm_pp/distance/intervals/permanent/qc_1068_362.json`](../../codes/css/cpm_pp/distance/intervals/permanent/qc_1068_362.json).
Their supports use `.cpm` indices `s*L + b`. To test them against the NPZ
matrices, map each index `c` to `(c mod L)*P + c div L`.

## Results

The result files hold the 22 points plotted in Fig. 10(b), for the three
(4, 12) codes of the matched-degree series.

- `fer_unified_decoder_points.csv`: 16 regular points, all fully
  postprocessed. The `decoder` column gives the schedule.
- `deep_1e7_final_live_points.csv`: 6 low-FER deep-run points, all fully
  postprocessed. `frames` and `final_failures` are cumulative totals for each
  point.
- `deep_1e7_final_live_summary.json`: the aggregate over the deep-run tasks.
  Every primary and conditional replay is processed, and `validation_errors`
  is empty.
- `figure_validation.json`: checks of all 22 plotted points against exact
  two-sided 95% Clopper-Pearson intervals, and the refitted Gaussian
  parameters (`alpha = 0.265`).

The plotted error bars are the `ci95_low` and `ci95_high` columns of the two
point files, which are exact two-sided 95% Clopper-Pearson intervals for
`final_failures` out of `frames`. The N = 3684, p = 0.055 point has 2 failures
in 10,968,750 frames, so its confidence interval is wide. Rebuild the full figure with
`python scripts/plot_de_fer_combined.py`, or panel (b) alone with
`python scripts/plot_de_fer_combined.py --panel-b-only`.

The decoder schedule is recorded in the `decoder` column of
`fer_unified_decoder_points.csv`. It runs SPA and NMS as separate stages, with
a CPM-specific repair step after each stage.

The noise is code-capacity depolarizing noise: each qubit independently has an
X, Y or Z error with probability `p/3` each, and `p` in the result files is
the total. A frame fails if a syndrome is left unresolved or the residual
error is a nontrivial logical. The repository does not record whether the X
and Z sectors were decoded separately.
