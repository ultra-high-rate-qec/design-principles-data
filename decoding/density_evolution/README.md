# Density-evolution data

`de_codes.json` (schema `de-plotted-code-reconstruction-v1`) gives the full
exponent and shift arrays, with source hashes, for the CPM-PP and
lifted-product codes plotted in the density-evolution analysis. The codes can
be rebuilt from these arrays alone, with no random-number state.

The other files hold the finite-code results at a target FER of 0.5:

- `p50.tsv`: the crossing table, one row per degree profile and block
  length, with the density-evolution threshold `p_de` beside each crossing.
  `scripts/plot_fer_p50_de.py` and `scripts/plot_de_fer_combined.py` read this
  file.
- `pooled_fer.tsv`: FER at each physical error rate, pooled over the codes
  of one profile and block length. `ci95_low` and `ci95_high` are the 95%
  Wilson score interval for `failures` out of `frames`.
- `de_thresholds.json`: the density-evolution thresholds per degree profile.
- `SHA256SUMS`: hashes of the four data files.
