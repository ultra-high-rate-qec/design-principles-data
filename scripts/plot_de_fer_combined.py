#!/usr/bin/env python3
"""The density-evolution comparison as one full-width, two-panel figure.

Panel (a) is the finite-code midpoint against the ensemble threshold across
degree distributions; panel (b) is the measured waterfall of three $(4,12)$
codes with the threshold marked.

Colour encodes $(J,L)$ in (a) and blocklength in (b).  Panel (b) uses a
single-hue ramp from the shared palette, light to dark with increasing $n$.

The aggregate and palette of (a) come from ``plot_fer_p50_de``.  The
binomial-likelihood Gaussian fits of (b) come from
``plot_current_unified_snapshot``.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path

import numpy as np
from matplotlib.lines import Line2D
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib.pyplot as plt
import paper_style as ps
import plot_current_unified_snapshot as fer
import plot_fer_p50_de as de

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "generated/cpm_pp_de_fer_combined.pdf"


def _blend(color: str, toward: str, fraction: float) -> str:
    """Mix two hex colours."""
    a, b = (np.array([int(c.lstrip("#")[i:i + 2], 16) for i in (0, 2, 4)])
            for c in (color, toward))
    return "#" + "".join(f"{v:02x}" for v in np.rint((1 - fraction) * a + fraction * b).astype(int))


# One hue from the shared palette, light to dark with increasing blocklength.
# ps.PURPLE is the midpoint; the ends are 35% mixes toward white and black.
BLOCKLENGTH_RAMP = [
    _blend(ps.PURPLE, "#ffffff", 0.35),
    ps.PURPLE,
    _blend(ps.PURPLE, "#000000", 0.35),
]

# Panel (a) is drawn at equal aspect.
FIG_HEIGHT = 3.1
WIDTH_RATIOS = (1.0, 1.22)


def _cpm_rows() -> list[dict[str, str]]:
    path = ROOT / "decoding/density_evolution/p50.tsv"
    with path.open(newline="") as handle:
        rows = [r for r in csv.DictReader(handle, delimiter="\t") if r["family"] == "CPM-PP"]
    if not rows:
        raise RuntimeError(f"no CPM-PP rows in {path}")
    return rows


def _profile_label(profile: str) -> str:
    match = re.fullmatch(r"cpm-j(\d+)-l(\d+)", profile)
    if match is None:
        raise RuntimeError(f"unexpected profile {profile}")
    return rf"$({match[1]},{match[2]})$"


def panel_a(ax, rows: list[dict[str, str]]) -> None:
    profiles = sorted(
        {r["profile"] for r in rows},
        key=lambda p: tuple(map(int, re.fullmatch(r"cpm-j(\d+)-l(\d+)", p).groups())),
    )
    colors = de.cpm_palette(profiles)
    limits = [float(r[key]) for r in rows for key in ("p50", "p_de")]
    lower, upper = min(limits) - 0.003, max(limits) + 0.003

    ps.apply_grid(ax)
    ax.plot([lower, upper], [lower, upper], "--", color=ps.MUTED,
            lw=ps.AXES_LW, zorder=1)
    for profile in profiles:
        pair = sorted((r for r in rows if r["profile"] == profile),
                      key=lambda r: int(r["N"]))
        ax.plot([float(r["p50"]) for r in pair], [float(r["p_de"]) for r in pair],
                color=colors[profile], lw=0.8, alpha=0.85, zorder=2)
        for index, row in enumerate(pair):
            x, y = float(row["p50"]), float(row["p_de"])
            ax.errorbar(
                [x], [y],
                xerr=[[x - float(row["ci95_low"])], [float(row["ci95_high"]) - x]],
                fmt="o", ms=3.6, mfc="white" if index == 0 else colors[profile],
                mec=colors[profile], mew=0.9, ecolor=colors[profile],
                elinewidth=ps.ERRORBAR_LW, capsize=1.3, zorder=3,
            )
    ax.set(xlim=(lower, upper), ylim=(lower, upper),
           xlabel=r"finite-code $p_{50}$ (SPA-100, FER $=0.5$)",
           ylabel=r"density-evolution $p_{\mathrm{DE}}$")
    ax.set_aspect("equal", adjustable="box")

    lift = ps.boxed_legend(
        ax,
        handles=[
            Line2D([0], [0], marker="o", ls="none", ms=3.6, mfc="white",
                   mec=ps.INK, mew=0.9, label="smaller lift"),
            Line2D([0], [0], marker="o", ls="none", ms=3.6, mfc=ps.INK,
                   mec=ps.INK, label="larger lift"),
        ],
        loc="upper left", fontsize=6.4, handletextpad=0.35, labelspacing=0.22,
        borderaxespad=0.35,
    )
    ax.add_artist(lift)
    ps.boxed_legend(
        ax,
        handles=[Line2D([0], [0], marker="o", ls="none", ms=3.2,
                        mfc=colors[p], mec=colors[p], label=_profile_label(p))
                 for p in profiles],
        title=r"$(J,L)$", loc="lower right", ncol=3, fontsize=5.8,
        title_fontsize=6.2, columnspacing=0.5, handletextpad=0.2,
        labelspacing=0.18, borderaxespad=0.35,
    )


def panel_b(ax) -> float:
    """Draw the waterfalls; return the shared-width prefactor the caption quotes."""
    results = ROOT / "decoding/code_capacity"
    rows = [r for r in csv.DictReader((results / "fer_unified_decoder_points.csv").open())
            if r["fully_postprocessed"] == "True"]
    deep = list(csv.DictReader((results / "deep_1e7_final_live_points.csv").open()))
    fittable = [r for r in rows + deep if r["fully_postprocessed"] == "True"]
    series = {
        code: (
            np.array([float(r["p"]) for r in fittable if r["code"] == code]),
            np.array([float(r["frames"]) for r in fittable if r["code"] == code]),
            np.array([float(r["final_failures"]) for r in fittable if r["code"] == code]),
        )
        for code in fer.CODES
    }
    individual = fer._fit_individual(series)
    alpha = fer._fit_alpha_at_threshold(series)

    ps.apply_grid(ax)
    grid = np.linspace(0.01, 0.09, 700)
    for code, color in zip(fer.CODES, BLOCKLENGTH_RAMP, strict=True):
        p50, sigma = individual[code]
        ax.plot(grid, norm.cdf((grid - p50) / sigma), color=color,
                lw=ps.LINE_LW, zorder=2)
        ax.plot(grid, norm.cdf((grid - fer.P_DE) / (alpha / math.sqrt(fer.NQ[code]))),
                color=color, lw=0.9, ls=(0, (3.2, 1.8)), alpha=0.95, zorder=2)
        for source, filled in ((rows, True), (deep, False)):
            points = sorted((r for r in source if r["code"] == code),
                            key=lambda r: float(r["p"]))
            if not points:
                continue
            x = [float(r["p"]) for r in points]
            y = [float(r["fer"]) for r in points]
            low = [float(r["ci95_low"]) for r in points]
            high = [float(r["ci95_high"]) for r in points]
            ax.errorbar(
                x, y,
                yerr=[[a - b for a, b in zip(y, low, strict=True)], [a - b for a, b in zip(high, y, strict=True)]],
                fmt=fer.MARKER[code], ms=3.2 if filled else 4.2, ls="none",
                color=color, mfc=color if filled else "white", mec=color, mew=0.9,
                ecolor=color, elinewidth=ps.ERRORBAR_LW, capsize=1.5, zorder=3,
                label=fer.LABEL[code] if filled else None,
            )
    ax.set_yscale("log")
    ax.set(xlim=(0.01, 0.09), ylim=(1e-8, 1),
           xlabel=r"physical error probability $p$",
           ylabel="logical frame error rate")
    ax.axvline(fer.P_DE, color=ps.MUTED, lw=ps.AXES_LW, ls=(0, (5, 3)), zorder=1)
    ax.text(fer.P_DE - 0.0012, 1.6e-8, r"$p_{\mathrm{DE}}$", fontsize=6.8,
            color=ps.MUTED, ha="right")
    ps.boxed_legend(ax, loc="upper left", fontsize=6.4, handletextpad=0.35,
                    labelspacing=0.25, borderaxespad=0.35)
    return alpha


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel-b-only", action="store_true",
                        help="export only the code-capacity FER panel")
    args = parser.parse_args()
    ps.use_paper_style()
    if args.panel_b_only:
        fig, ax = plt.subplots(figsize=(3.95, FIG_HEIGHT))
        alpha = panel_b(ax)
        ax.set_title("(b)", loc="left", pad=3.0)
        out = OUT.with_name("cpm_pp_fer_panel_b.pdf")
    else:
        fig, axes = plt.subplots(
            1, 2, figsize=(ps.TEXT_WIDTH, FIG_HEIGHT),
            gridspec_kw={"width_ratios": list(WIDTH_RATIOS)},
        )
        panel_a(axes[0], _cpm_rows())
        alpha = panel_b(axes[1])
        for ax, tag in zip(axes, "ab", strict=True):
            ax.set_title(f"({tag})", loc="left", pad=3.0)
        out = OUT
    fig.tight_layout(pad=0.35, w_pad=1.4)
    out.parent.mkdir(parents=True, exist_ok=True)
    ps.save(fig, out)
    # Quoted in the caption.
    print(f"shared-width prefactor alpha = {alpha:.4f}")
    print(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
