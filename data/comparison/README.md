# Cross-family comparison data

## Files

- `code_families.csv`: one row per code instance, for the literature families
  and for this work's halved non-CSS family. The distance is the bracket
  `d_lo` to `d_hi`, with `d_bound` giving its type. The `origin` column is
  `literature` for the 280 published instances and `repo` for the 172 halved
  rows.

The 172 halved rows are a subset of the catalogues in
[`codes/plain_fold/`](../../codes/plain_fold/README.md) and
[`codes/reverse_fold/`](../../codes/reverse_fold/README.md), which hold the code
definitions and certificate status. Each row agrees with its catalogue entry
on `(J,L)`, `P`, `n`, `k` and the distance bracket.

The CPM pair-partition family is not in `code_families.csv`.
`scripts/plot_families.py` reads it from
[`../cpm_pp_frontier/cpm_pp_distance_frontier.csv`](../cpm_pp_frontier/cpm_pp_distance_frontier.csv),
which is also the source for the matched (J, L) and column-weight figures.
Do not add CPM pair-partition rows here.

## How the figures use these files

`scripts/halved_table.py` loads the halved family for Figs. 3 and 4 from the
`Halved non-CSS (this work)` rows of `code_families.csv`. It adds one cell from
the reversing-fold catalogue, the (4,16) P56 code `[[448,227,14–18]]`, which the
CSV leaves out of the cross-family comparison.

The following catalogued codes are absent from the CSV and are not drawn in
Figs. 3 and 4:

- reversing folds: (3,8) P125 `[[500,127,13]]`, whose cell `halved_table.py`
  also excludes by name; (4,10) P19 `[[95,22,11]]`; (4,10) P46 `[[230,49,<=22]]`
  and `[[230,50,<=21]]`; (4,12) P18 `[[108,39,6]]`; (4,16) P32
  `[[256,131,10–11]]`.
- plain (4,10) folds: twelve of the 33 realizations in
  [`codes/plain_fold/j4l10/CATALOGUE.md`](../../codes/plain_fold/j4l10/CATALOGUE.md).
  They are the selected entries at P16, P18, P20, P22, P26, P34, P40, P42, P44
  and P88, and the alternatives `plain_j4l10_evenfixed_p20_a1_b3` and
  `plain_j4l10_voltage_seed14_p22`.

`scripts/gen_family_panels.py` draws the cross-family figure
`noncss_kd2n_panels.pdf` with the panel code in `scripts/plot_families.py`.
Panel (a) compares families at any check weight. Panel (b) restricts the
comparison to check weights 8 to 10, uses marker fill to separate the three
weights, and draws the (3,8) and (4,10) pair-partition templates as separate
series. Both panels use codes with n <= 900; the window filters the data as
well as the axis.

## Which families are plotted

Every plotted family except the two pair-partition families must consist of
published instances (`origin = literature`). A comparison family stands for
what its authors' construction reaches, so instances that this work's own
search found for another group's construction are left out.
`plot_families._check_literature_only()` fails the build if a plotted
comparison family has a non-literature row.

The CSV also holds rows that are not plotted:

- `Lifted product` (7 literature rows) is unplotted. Inside the plotted window
  its frontier is the single GHP code `[[882,24,18-24]]` at `kd^2/n = 15.7`,
  and the text does not discuss the family.
- `APM/Kasai` (6 literature rows) is unplotted. Its smallest instance is
  `[[1152,580,<=12]]`, outside the window, and the text does not discuss the
  family.

The comparison sets follow Fig. 1 of arXiv:2607.27644, plus the families the
manuscript text discusses. The QC-LP and APM instances taken from the sources
that figure cites are:

| family | source | instances | n |
|---|---|---|---|
| `Lifted product` | Cain et al. 2026, `2603.28627` Ext. Data Tab. 2 | 4 QC-LP | 1122-5278 |
| `APM/Kasai` | Zhao et al. 2026, `2604.16209` Tab. A1 | 5 | 1152-4608 |
| `APM/Kasai` | Kasai 2026, `2601.08824` Sec. 6 | `[[9216,4612,<=48]]` | 9216 |

Two of these reproduce the `kd^2/n` values quoted in Table 1 of
arXiv:2607.27644: APM `[[2304,1156,<=14]]` gives 98.3 and `lp20^{3,7}` gives
112. None of them has `n <= 900`, so they change no plotted point. Plotting
either family requires an entry in `FAMILIES` in `scripts/plot_families.py` and
a larger `--xmax` for `scripts/gen_family_panels.py`. At `--xmax 10000` the
Kasai code alone reaches `kd^2/n = 1153`, which compresses every other family
toward the baseline.

Two sources cited by that figure were not transcribed:

- Webster et al. `2602.11457` Tab. 1 (generalized bicycle, `[[30,8,4]]` to
  `[[510,16,24]]`, peak `kd^2/n = 18.1`). The generalized toric and bicycle
  rows already in the CSV reach higher values, up to 44.1 for Panteleev and
  Kalachev's `[[254,28,14-20]]`.
- Xu et al. `2308.08648` (QC-LP) states no `[[n,k,d]]` in its text; its codes
  appear only in a figure.
