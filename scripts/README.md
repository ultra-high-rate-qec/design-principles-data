# Script guide

Run commands from the repository root. The entry points are `make validate`,
`make test` and `make figures`, which write outputs to the ignored
`generated/`.

| Purpose | Scripts |
| --- | --- |
| Repository and input checks | `validate_repository.py` |
| Family algebra, witnesses and summaries | `validate_plain_fold*.py`, `validate_reverse_fold.py`, `validate_reverse_fold_j4l10_parents.py`, plus the family-local validators `codes/css/binomial_n372/validate_instances.py` and `codes/group_algebra/zsz_lp_fold/verify.py` |
| Publication plots | `plot_*.py`, `gen_family_panels.py`, `gen_fold95_ler.py`, `gen_halved_frontier.py`, `gen_pairing_graphs.py` |
| Shared plotting, validation and input logic | `paper_style.py`, `halved_table.py`, `catalogue_files.py`, `fold_common.py` |
| Regression checks | `test_*.py` |

`make validate` runs `validate_repository.py`, which also runs the two
family-local validators. Three plotting scripts are also imported by other
figure scripts: `gen_family_panels.py` imports `plot_families.py`, and
`plot_de_fer_combined.py` imports `plot_fer_p50_de.py` and
`plot_current_unified_snapshot.py`.
