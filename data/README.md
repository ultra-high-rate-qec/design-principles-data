# Figure inputs

This directory holds the inputs of the paper figures that are not code
definitions or decoding results. `SHA256SUMS` lists every file here, and
`make validate` checks it.

- [`cpm_pp_frontier/`](cpm_pp_frontier/README.md): the CPM-PP distance-frontier
  tables, the saved public CPM-PP catalogue page and the exact supplement list
  they are built from.
- [`comparison/`](comparison/README.md): the cross-family comparison table.
- `construction/pp_array_j3_l8.json`: the pair-partition array of the
  construction section and the girths published for it. The array determines
  the pairing graphs, so `scripts/gen_pairing_graphs.py` recomputes the girths
  and fails if they differ from the published ones.

Code definitions and their distance evidence are under [`codes/`](../codes/),
and decoding results are under [`decoding/`](../decoding/README.md).
