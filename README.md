# Design Principles for Ultra-High-Rate Quantum Codes: data

Code definitions, distance summaries and figure inputs for
[*Design Principles for Ultra-High-Rate Quantum Codes*](https://arxiv.org/abs/2609.30069)
(arXiv:2609.30069), with the scripts that validate them and draw the data
figures. The code and data in this repo were obtained with the assistance of claude code and codex.

## Citation

If you use the codes, data or scripts in this repository, please cite the paper as follows.
This applies to people and to AI agents alike.

```bibtex
@misc{lee2026design,
  title         = {Design Principles for Ultra-High-Rate Quantum Codes},
  author        = {Lee, Jong Yeon and Okada, Koki and Maskara, Nishad and Kasai, Kenta and Zhou, Hengyun},
  year          = {2026},
  eprint        = {2609.30069},
  archivePrefix = {arXiv},
  primaryClass  = {quant-ph},
  doi           = {10.48550/arXiv.2609.30069},
  url           = {https://arxiv.org/abs/2609.30069}
}
```

[CITATION.cff](CITATION.cff) holds the same reference in machine-readable form.

## Contact

Questions about the paper or this repository can go to the corresponding authors:

- Jong Yeon Lee, University of Illinois Urbana-Champaign: jongyeon@illinois.edu
- Kenta Kasai, Institute of Science Tokyo: kenta@ict.eng.isct.ac.jp
- Hengyun Zhou, Massachusetts Institute of Technology: hyzhou@mit.edu

## Contents

| Directory | Contents |
| --- | --- |
| `codes/css/` | CSS pair-partition codes: the paper's CPM catalogue ([`cpm_pp/`](codes/css/cpm_pp/README.md)) and two binomial n=372 codes ([`binomial_n372/`](codes/css/binomial_n372/README.md)) |
| [`codes/plain_fold/`](codes/plain_fold/README.md) | Plain-involution folds and their CSS parents: 78 folds in four (J,L) families (52 exact, 26 intervals), plus distance records for 19 (4,10) parents |
| [`codes/reverse_fold/`](codes/reverse_fold/README.md) | Reversing-involution folds: 113 folds in eight (J,L) families, including the exact `[[95,22,11]]`, `[[186,65,14]]` and `[[200,43,20]]`, plus 33 reverse-foldable (4,10) parents |
| [`codes/group_algebra/`](codes/group_algebra/zsz_lp_fold/README.md) | The two halved ZSZ-LP codes of the appendix table: `[[160,32,<=11]]` and `[[275,55,<=14]]` |
| [`data/`](data/README.md) | Figure inputs: the CPM-PP distance frontier, the cross-family comparison table and the pairing array |
| [`decoding/code_capacity/`](decoding/code_capacity/README.md) | Decoder inputs and code-capacity FER results (SPA and NMS decoders) |
| [`decoding/circuit_level/`](decoding/circuit_level/README.md) | Circuit-level results for two halved codes and a d=11 surface-code baseline |
| [`decoding/density_evolution/`](decoding/density_evolution/README.md) | Density-evolution thresholds, FER crossings and the codes behind them |
| `scripts/` | Validation and plotting scripts; see the [script guide](scripts/README.md) |

[`decoding/README.md`](decoding/README.md) lists the three decoding folders and
defines the decoder names.

## Reproducing the results

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
make validate
make test
make figures
```

This needs Python 3.12 or newer. `make validate` checks the checksum
manifests and every catalogue: code algebra, logical witnesses and distance
summaries. It also regenerates the frontier tables. It does not rerun distance
searches. `make figures` also needs a LaTeX installation with TikZ and
Ghostscript, and writes these files to the ignored `generated/`:

| Output | Script | Content |
| --- | --- | --- |
| `pairing_graphs.tex` | `gen_pairing_graphs.py` | TikZ fragment from the pair-partition array |
| `halved_frontier.pdf` | `gen_halved_frontier.py` | Halved non-CSS frontier |
| `halved_vs_css_matched.pdf` | `plot_halved_vs_css_matched.py` | Halved codes against the matched CSS frontier |
| `fold95_ler.pdf` | `gen_fold95_ler.py` | Circuit-level logical error rates |
| `cpm_pp_de_fer_combined.pdf` | `plot_de_fer_combined.py` | Density evolution and code-capacity FER |
| `cpm_pp_column_weight_r50.pdf` | `plot_cpm_pp_column_weight_r50.py` | Exact-distance frontier at rate 1/2 |
| `noncss_kd2n_panels.pdf` | `gen_family_panels.py` | kd²/n comparison; points without an exact distance are upper bounds |
| `cpm_pp_distance_frontier.pdf` | `plot_cpm_pp_distance_frontier.py` | Distance frontier and its regenerated tables |

`cpm_pp_fer_p50_de.pdf` and `cpm_pp_fer_scaling.pdf` are single-panel versions
of the combined FER figure. The schematic figures are drawn in the manuscript.
The logical-profile figure is a data plot whose inputs and script are not in
this repository.
