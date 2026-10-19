#!/usr/bin/env python3
"""Column weight at fixed design rate 1/2: (3,12) against (4,16), one panel.

R_des = 1 - 2J/L is 0.500 for both (3,12) and (4,16), so the two families
share one set of axes.  Each family is drawn with its codes and the line
d = n delta_JL.

Input is the tracked frontier table.  delta_JL is read from that table.

Usage:
    python scripts/plot_cpm_pp_column_weight_r50.py \\
        data/cpm_pp_frontier/cpm_pp_distance_frontier.csv --output-dir generated
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from matplotlib.lines import Line2D

import paper_style

# Colour and marker per (J, L), from the shared palette.
STYLE = {(3, 12): (paper_style.GREEN, "^"), (4, 16): (paper_style.PURPLE, "P")}
FAMILIES = [(3, 12), (4, 16)]
XMAX = 2900
YMAX = 26


def load(csv_path: Path) -> tuple[dict, dict]:
    codes: dict[tuple[int, int], list[dict]] = {key: [] for key in FAMILIES}
    delta: dict[tuple[int, int], float] = {}
    with csv_path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            key = (int(row["J"]), int(row["L"]))
            if key not in codes:
                continue
            codes[key].append({
                "N": int(row["N"]), "d": int(row["d"]),
                "girth": int(row["girth"]),
            })
            delta[key] = float(row["delta_JL"])
    for key in FAMILIES:
        if not codes[key]:
            raise ValueError(f"no rows for family {key} in {csv_path}")
        codes[key].sort(key=lambda c: c["N"])
        rate = 1 - 2 * key[0] / key[1]
        if abs(rate - 0.5) > 1e-12:
            raise ValueError(f"family {key} has design rate {rate}, not 1/2")
    return codes, delta


def plot(codes: dict, delta: dict, output_dir: Path) -> None:
    paper_style.use_paper_style()
    fig, ax = paper_style.column_figure(2.85)

    reach = {}
    for key in FAMILIES:
        color, marker = STYLE[key]
        family = codes[key]
        reach[key] = {c["d"]: c["N"] for c in reversed(family)}
        ax.plot([c["N"] for c in family], [c["d"] for c in family],
                color=color, linewidth=paper_style.LINE_LW, zorder=3)
        for code in family:
            ax.plot(code["N"], code["d"], marker=marker, markersize=4.2,
                    linestyle="none", markeredgewidth=0.8,
                    markeredgecolor=color, markerfacecolor=color,
                    zorder=4)
        xend = min(XMAX, (YMAX + 2) / delta[key])
        ax.plot([0, xend], [0, xend * delta[key]], color=color,
                linewidth=paper_style.AXES_LW, linestyle=(0, (4, 2.4)),
                alpha=0.9, zorder=1)

    # Blocklengths at the largest distance both families reach, printed below.
    d0 = max(set(reach[FAMILIES[0]]) & set(reach[FAMILIES[1]]))
    n3, n4 = reach[FAMILIES[0]][d0], reach[FAMILIES[1]][d0]
    ax.set_xlim(0, XMAX)
    ax.set_ylim(0, YMAX)
    paper_style.apply_grid(ax)
    ax.set_xlabel(r"Blocklength $n$")
    ax.set_ylabel(r"Distance $d$")


    ax.legend(
        handles=[
            *(Line2D([0], [0], color=STYLE[key][0], marker=STYLE[key][1],
                     markerfacecolor=STYLE[key][0], markersize=4.2,
                     linewidth=paper_style.LINE_LW,
                     label=rf"$J={key[0]}$, $L={key[1]}$")
              for key in FAMILIES),
            Line2D([0], [0], color=paper_style.MUTED,
                   linewidth=paper_style.AXES_LW,
                   linestyle=(0, (4, 2.4)), label=r"$d=n\delta_{J,L}$"),
        ],
        loc="center right", bbox_to_anchor=(1.0, 0.38), frameon=False,
        handlelength=2.0, borderpad=0.2, labelspacing=0.35,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(pad=0.35)
    for ext in ("pdf", "png"):
        paper_style.save(fig, output_dir / f"cpm_pp_column_weight_r50.{ext}")
    print(f"d={d0}: n {n3} -> {n4} ({n3 / n4:.2f}x fewer qubits); "
          f"ensemble predicts {delta[FAMILIES[1]] / delta[FAMILIES[0]]:.2f}x")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("frontier_csv", type=Path,
                        help="Tracked CPM-PP frontier table")
    parser.add_argument("--output-dir", type=Path, default=Path("generated"))
    args = parser.parse_args()
    codes, delta = load(args.frontier_csv)
    plot(codes, delta, args.output_dir)


if __name__ == "__main__":
    main()
