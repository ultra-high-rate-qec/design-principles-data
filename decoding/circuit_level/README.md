# Circuit-level results

This folder holds memory-experiment results at 20 syndrome extraction rounds
for two halved non-CSS codes and a distance-matched surface-code baseline.

| file | contents |
| --- | --- |
| `fold95.json` | results for `[[95,22,11]]` at five physical error rates |
| `fold186.json` | result for `[[186,65,14]]` at p = 0.1% |
| `surface_d11.json` | results for the d = 11 rotated surface code at the same five error rates |
| `manuscript.csv` | the manuscript table, derived from `fold95.json` and `fold186.json` |

Each JSON file gives the code, schedule, noise model and decoder, and for each
physical error rate the shots, failures, `P_L` and the per-logical-qubit,
per-round rate, in total and by basis.

The code records are in [`../../codes/reverse_fold/`](../../codes/reverse_fold/README.md).
`[[95,22,11]]` and `[[186,65,14]]` are the spec entries
[`reverse_j4l10_p19_k22`](../../codes/reverse_fold/j4l10/specs/reverse_j4l10_p19_k22.json) and
[`reverse_j4l12_p31_k65`](../../codes/reverse_fold/j4l12/specs/reverse_j4l12_p31_k65.json),
whose `lower_bound_summary` records the exclusion behind each exact distance.

## Reading the results

- Each value in `manuscript.csv` is recomputed from the `shots`, `failures`,
  `rounds` and `k` in the summary files. Intervals are exact Poisson 95%
  intervals, `eps_round = 1 - (1 - P_L)^(1/R)` and
  `eps_round_logical = 1 - (1 - P_L)^(1/Rk)`.
- Each shot measures one basis. `P_L` is the shot-weighted average of the X
  and Z block rates, and `by_basis` gives the split.
- The `[[186,65,14]]` run had zero failures. Its rates are 95% rule-of-three
  upper bounds, written with a leading `<` in `manuscript.csv`.

## The surface-code baseline

`surface_d11.json` runs the d = 11 rotated surface code under fold95's noise
model (`p_2q = p_reset = p_meas = p`, `p_1q = p_idle = 0`) at the same five
error rates and R = 20, decoded by belief-matching at the published
Higgott-Breuckmann defaults. The two codes can be compared directly on block
`P_L`.

`eps` is a per logical qubit, per round rate. A bundle of 22 surface patches
encodes as many logical qubits as fold95 and fails with probability
`1 - (1 - P_L)^22`; its per-logical, per-round rate equals the single-patch
`eps`. At equal block `P_L` and small `P_L`, fold95's `eps` is about 22 times
smaller than the surface code's, because `R k` is 440 for fold95 and 20 for
one surface patch.

Both codes have d = 11, so the distance-limited exponent is
`floor((d+1)/2) = 6`. The fitted exponents are least-squares slopes of
`log10(eps)` against `log10(p)`. The surface code fits `p^5.62` over all five
points. fold95 fits `p^10.24` over the four points with `P_L < 0.1`, which is
steeper than distance-limited and indicates that fold95 operates near its
threshold. `scripts/gen_fold95_ler.py` prints both slopes.

The two setups differ in two ways:

- Decoder. fold95 uses a symplectic belief-propagation decoder with relay and
  maximum-likelihood post-processing. The surface code uses belief-matching.
- Idling. `p_idle = 0` for both, so neither circuit is charged for elapsed
  time. fold95's schedule is 11 CX layers deep and the surface code's is 4.
