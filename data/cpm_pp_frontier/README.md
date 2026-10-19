# CPM-PP distance frontier

`scripts/plot_cpm_pp_distance_frontier.py` builds the frontier figure and the
three tables below from the saved catalogue page, the exact supplement list and
the interval records in
[`codes/css/cpm_pp/distance/intervals/`](../../codes/css/cpm_pp/distance/intervals/).
`make validate` regenerates the tables and checks that they match the tracked
copies byte for byte.

- `cpm_pp_distance_frontier.csv`: 72 codes on the exact per-(J, L) Pareto
  frontier in (N, d).
- `cpm_pp_distance_exact_off_frontier.csv`: exact codes that are plotted but
  left off the connected curves because another code in the same family
  dominates them. It holds `[[876,298,22]]`.
- `cpm_pp_distance_bounds.csv`: codes with an unresolved distance, plotted at
  the proved lower endpoint and not joined to the frontier. It holds
  `[[948,322]]` (22 to 80) and `[[1068,362]]` (26 to 84).
- `cpm_pp_distance_frontier_manifest.json`: the selection rule and the source
  files of the tables.

## Sources

- `pp_site_catalogue.html`: a copy of the public CPM-PP catalogue page, which
  the script parses.
- `exact_supplement.json`: 16 exact codes that are not on that page, as a
  `verified-cpm-pp-exact-supplement-v1` record list. Each record gives n, k,
  the distance, J, L, P and the girth, and `evidence` names the file or folder
  under `codes/` that holds its definition or distance record:
  - six construction folders in
    [`codes/css/cpm_pp/distance/constructions/`](../../codes/css/cpm_pp/distance/constructions/),
    whose witness hashes the records repeat;
  - the `[[372,130,18]]` record and the `[[876,298,22]]` interval record in
    [`codes/css/cpm_pp/distance/`](../../codes/css/cpm_pp/distance/README.md);
  - five reverse-foldable (4,10) parents in
    [`codes/reverse_fold/j4l10/distance/`](../../codes/reverse_fold/j4l10/distance/)
    and the (3,8) P97 parent `[[776,198,20]]` in
    [`codes/plain_fold/j3l8/distance/`](../../codes/plain_fold/j3l8/distance/).

  Two records, `[[110,28,10]]` (P11) and `[[370,80,22]]` (P37), have
  `evidence` null: their definitions are not in this repository. The
  reverse-foldable P37 parent in `codes/reverse_fold/j4l10/` has the same
  parameters and is recorded with only an upper bound of 22; the repository
  does not record whether it is the same code.

`make validate` checks every record that names evidence against it: the
parameters and exact distance of each parent record, the witness hashes of
each construction folder, and the stored logicals of `[[372,130,18]]`.
