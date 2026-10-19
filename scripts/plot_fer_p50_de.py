#!/usr/bin/env python3
"""Plot the FER=0.5 approach to density evolution from compact aggregates."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import re

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

import paper_style


REPO_ROOT = Path(__file__).resolve().parents[1]
ROOT = REPO_ROOT / "decoding/density_evolution"
OUTPUT_ROOT = REPO_ROOT / "generated"
CPM_BASE = {3: "#1F5A94", 4: "#D98E04", 5: "#6B7D2A"}


def cpm_palette(profiles: list[str]) -> dict[str, str]:
    def rgb(value: str) -> np.ndarray:
        value = value.lstrip("#")
        return np.asarray([int(value[i:i+2], 16) / 255 for i in (0, 2, 4)])
    def hx(value: np.ndarray) -> str:
        return "#" + "".join(f"{v:02x}" for v in np.rint(255*np.clip(value, 0, 1)).astype(int))
    out = {}
    white = rgb("#FFFFFF")
    for j in (3, 4, 5):
        group = sorted((p for p in profiles if p.startswith(f"cpm-j{j}-")), key=lambda p: int(p.rsplit("l", 1)[1]))
        for index, profile in enumerate(group):
            mix = 0.48 * (1.0 - index / max(1, len(group)-1))
            out[profile] = hx((1-mix)*rgb(CPM_BASE[j]) + mix*white)
    return out


def setup() -> None:
    paper_style.use_paper_style()


def plot_cpm_pp(rows: list[dict[str, object]]) -> dict[str, object]:
    """Plot the CPM-PP rows of p50.tsv: finite-code p50 against the DE threshold."""
    selected = [row for row in rows if row["family"] == "CPM-PP"]
    profiles = sorted(
        {str(row["profile"]) for row in selected},
        key=lambda p: tuple(map(int, re.fullmatch(r"cpm-j(\d+)-l(\d+)", p).groups())),
    )
    colors = cpm_palette(profiles)
    small = [row for row in selected if int(row["N"]) == min(int(x["N"]) for x in selected if x["profile"] == row["profile"])]
    large = [row for row in selected if int(row["N"]) == max(int(x["N"]) for x in selected if x["profile"] == row["profile"])]
    limits = [float(row[key]) for row in selected for key in ("p50", "p_de")]
    lower, upper = min(limits)-.003, max(limits)+.003

    # Square axes with the family key beneath them.
    fig, ax = paper_style.column_figure(3.75)
    ax.plot([lower, upper], [lower, upper], "--", color=paper_style.MUTED,
            lw=paper_style.LINE_LW * 0.8, zorder=1)
    for profile in profiles:
        pair = sorted((row for row in selected if row["profile"] == profile), key=lambda row: int(row["N"]))
        xs = [float(row["p50"]) for row in pair]
        ys = [float(row["p_de"]) for row in pair]
        ax.plot(xs, ys, color=colors[profile], lw=paper_style.LINE_LW * 0.7,
                alpha=.85, zorder=2)
        for index, row in enumerate(pair):
            x = float(row["p50"]); y = float(row["p_de"])
            ax.errorbar(
                [x], [y],
                xerr=[[x-float(row["ci95_low"])], [float(row["ci95_high"])-x]],
                fmt="o", ms=paper_style.MARKER_SIZE + 0.6,
                mfc="white" if index == 0 else colors[profile],
                mec=colors[profile], mew=0.9, ecolor=colors[profile],
                elinewidth=paper_style.ERRORBAR_LW, capsize=1.4, zorder=3,
            )
    small_rmse = math.sqrt(np.mean([(float(row["p_de"])-float(row["p50"]))**2 for row in small]))
    large_rmse = math.sqrt(np.mean([(float(row["p_de"])-float(row["p50"]))**2 for row in large]))
    ax.text(.035, .955,
            f"small-lift RMSE: {small_rmse:.5f}\nlarge-lift RMSE: {large_rmse:.5f}",
            transform=ax.transAxes, ha="left", va="top",
            fontsize=paper_style.ANNOT_SIZE,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": .9, "pad": 1.5})
    ax.set(xlim=(lower, upper), ylim=(lower, upper),
           xlabel=r"finite-code $p_{50}$ (SPA-100, FER $=0.5$)",
           ylabel="density-evolution threshold")
    ax.set_aspect("equal", adjustable="box")
    paper_style.apply_grid(ax)
    handles = []
    for profile in profiles:
        m = re.fullmatch(r"cpm-j(\d+)-l(\d+)", profile)
        label = rf"$({m[1]},{m[2]})$"
        handles.append(Line2D([0], [0], marker="o", ls="none",
                              ms=paper_style.MARKER_SIZE,
                              mfc=colors[profile], mec=colors[profile], label=label))
    size_handles = [
        Line2D([0], [0], marker="o", ls="none", ms=paper_style.MARKER_SIZE,
               mfc="white", mec=paper_style.INK, label="smaller lift"),
        Line2D([0], [0], marker="o", ls="none", ms=paper_style.MARKER_SIZE,
               mfc=paper_style.INK, mec=paper_style.INK, label="larger lift"),
    ]
    # Lift key inside the axes; family key under the axes.
    ax.legend(handles=size_handles, loc="lower right",
              handletextpad=.4, labelspacing=.3, borderaxespad=0.7)
    paper_style.below_legend(
        fig, handles, [h.get_label() for h in handles],
        ncol=6, y=0.0, title=r"$(J,L)$",
        columnspacing=.45, handletextpad=.25, labelspacing=.25,
    )
    fig.tight_layout(pad=.4, rect=(0, 0.145, 1, 1))
    paper_style.save(fig, OUTPUT_ROOT / "cpm_pp_fer_p50_de.pdf")
    paper_style.save(fig, OUTPUT_ROOT / "cpm_pp_fer_p50_de.png", dpi=320)
    plt.close(fig)

    return {"profiles": len(profiles), "small_rmse": small_rmse, "large_rmse": large_rmse,
            "small_gap_mean": float(np.mean([float(row["de_minus_p50"]) for row in small])),
            "large_gap_mean": float(np.mean([float(row["de_minus_p50"]) for row in large]))}


def main() -> None:
    setup()
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    with (ROOT / "p50.tsv").open(newline="") as handle:
        p50 = list(csv.DictReader(handle, delimiter="\t"))
    metrics = {
        "schema": "fer-de-broad-profile-plot-v1",
        "decoder": "SPA", "iterations": 100,
        "target_full_logical_fer": .5,
        "CPM-PP": plot_cpm_pp(p50),
    }
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
