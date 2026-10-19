#!/usr/bin/env python
"""Distance frontier of the halved non-CSS search, d(n) per (J, L) family.

Single column panel for the non-CSS section.  Each family is drawn as its
:func:`halved_table.staircase` frontier.  Cell selection and evidence tiers
come from ``halved_table``, shared with Fig. 4.

    filled marker   exact: a completed exhaustion met the witness, so d is proved
    open marker     an upper bound

Every frontier cell is drawn, including ``unmeasured`` cells that Fig. 4
removes with ``halved_table.withhold_unproved``; (4, 10) ends at 23 here and
at 20 in Fig. 4.

Style comes from ``paper_style``.  Hue encodes the column weight J and
lightness encodes L.

Usage:  python scripts/gen_halved_frontier.py [-o generated/halved_frontier.pdf]
"""

from __future__ import annotations

import argparse
import pathlib

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, MultipleLocator

import halved_table
import paper_style

HERE = pathlib.Path(__file__).resolve().parent
REPO_ROOT = HERE.parent
DATA = halved_table.FAMILIES

# Hue encodes J and lightness encodes L.
FAMILY_COLOUR = {
    "j3l8": "#9DC3E6", "j3l10": "#5B8FC9", "j3l12": "#2E5E9E", "j3l14": "#16365C",
    "j4l10": "#E0A0A0", "j4l12": "#C66060", "j4l14": "#9E2B2B", "j4l16": "#5E1212",
}

def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=pathlib.Path, default=DATA)
    ap.add_argument("--scale", default="linear", choices=["log", "linear"],
                    help="axis scale for both axes (default: linear)")
    ap.add_argument("-o", "--out", type=pathlib.Path,
                    default=REPO_ROOT / "generated/halved_frontier.pdf")
    a = ap.parse_args(argv)
    a.out.parent.mkdir(parents=True, exist_ok=True)

    rows = halved_table.cells(a.data)
    names = sorted({r["family"] for r in rows},
                   key=lambda f: next((r["J"], r["L"]) for r in rows if r["family"] == f))
    paper_style.use_paper_style()
    fig, ax = paper_style.column_figure(2.95)

    for name in names:
        fr = halved_table.staircase([r for r in rows if r["family"] == name])
        J, L = fr[0]["J"], fr[0]["L"]
        colour = FAMILY_COLOUR[name]
        marker = "o" if J == 4 else "s"
        ax.plot([r["n"] for r in fr], [r["ub"] for r in fr],
                color=colour, zorder=3, solid_capstyle="round", marker=marker,
                markerfacecolor=colour, markeredgewidth=0.0,
                label=r"$(%d, %d)$  $R=%.2f$" % (J, L, 1 - 2 * J / L))
        # An unproved cell is hollowed out over the filled series.
        solo = [r for r in fr if not r["exact"]]
        if solo:
            ax.plot([r["n"] for r in solo], [r["ub"] for r in solo],
                    ls="none", marker=marker,
                    markerfacecolor="white", markeredgecolor=colour,
                    markeredgewidth=0.8, zorder=4)

    ax.set_xlabel("block length $n$")
    ax.set_ylabel("distance bound $d$")
    if a.scale == "log":
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(40, 560)
        ax.set_ylim(3.8, 30)
        for axis, vals in ((ax.xaxis, [50, 100, 200, 400]),
                           (ax.yaxis, [4, 6, 8, 12, 16, 24])):
            axis.set_major_locator(plt.FixedLocator(vals))
            axis.set_major_formatter(plt.FixedFormatter([str(v) for v in vals]))
            axis.set_minor_formatter(plt.NullFormatter())
    else:
        # Linear axes from the origin, integer ticks on d.
        ax.set_xlim(0, 560)
        ax.set_ylim(0, 24)
        ax.xaxis.set_major_locator(MultipleLocator(100))
        ax.xaxis.set_minor_locator(MultipleLocator(50))
        ax.yaxis.set_major_locator(MaxNLocator(integer=True, steps=[1, 2, 5, 10]))
        ax.yaxis.set_minor_locator(MultipleLocator(1))
    paper_style.apply_grid(ax)
    # Legend under the axes.
    handles, labels = ax.get_legend_handles_labels()
    paper_style.below_legend(fig, handles, labels, ncol=3, y=0.0,
                             handletextpad=0.4, columnspacing=0.8,
                             labelspacing=0.3, handlelength=1.3)

    fig.tight_layout(pad=0.3, rect=(0, 0.17, 1, 1))
    paper_style.save(fig, a.out)
    print("wrote %s  (%d cells, %d families)" % (a.out.name, len(rows), len(names)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
