#!/usr/bin/env python
"""Halved CPM-PP frontier against the CPM-PP frontier, matched (J, L).

The window is n <= 600.  Six CSS frontiers extend beyond it and are cut by the
axes.

The halved side is read through ``halved_table``, shared with Fig. 3, and the
CSS side from ``cpm_pp_distance_frontier.csv``.

The halved codes are symplectic halvings of CPM-PP parents, so a halved cell at
(J, L, P) and the CSS instances at the same (J, L) have the same design rate
R_des = 1 - 2J/L.  Both families' realised k/n are within about one percent of
R_des over the plotted range.

One panel per (J, L), rows by column weight J and columns by increasing L.
All eight panels share one pair of axis limits.

Markers:

    CSS   exact catalogue distances.  Girth is not marked.
    fold  the value is the upper bound from a logical-operator witness.  A
          filled marker means a completed exhaustion met the witness, so the
          value is the exact distance; an open marker means the value is an
          upper bound.

Bracketed and unmeasured cells are both drawn open.  The brackets are in
``code_families.csv``.  Unmeasured cells are also withheld where the family has
an exact cell at a shorter n (:func:`halved_table.withhold_unproved`).  The rows
named in ``halved_table.UNPLOTTED`` are not drawn.

Every J = 3 family is exact over its whole range.  In the bottom row (4, 10),
(4, 12) and (4, 14) are exact up to some n and (4, 16) has no exact cell.  Every
(4, 16) cell is bracketed and has a proved lower bound.

The per-panel qubit-saving readout is printed to stdout.  The certified ratio
is quoted at the largest CSS-attained distance that the halved lower bound also
reaches; the witness ratio uses the halved upper bound.  The readout uses every
cell, including the six that :func:`halved_table.withhold_unproved` removes from
the panels; the (4, 12) witness ratio uses [[312,107,<=21]], one of those six.

Usage:  python scripts/plot_halved_vs_css_matched.py [-o generated/halved_vs_css_matched.pdf]
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import statistics

import matplotlib

matplotlib.use("Agg")
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator

import halved_table
import paper_style

HERE = pathlib.Path(__file__).resolve().parent
REPO_ROOT = HERE.parent
CSS_CSV = REPO_ROOT / "data/cpm_pp_frontier/cpm_pp_distance_frontier.csv"

# Row = column weight, column = increasing L.  The (4,10) CSS frontier includes
# the reverse-involution instances.
GRID = [[(3, 8), (3, 10), (3, 12), (3, 14)],
        [(4, 10), (4, 12), (4, 14), (4, 16)]]

CSS_C = paper_style.BLUE
FOLD_C = paper_style.VERMILION
INK = paper_style.INK
XMAX, YMAX = 600, 24

def load_css() -> dict[tuple[int, int], list[dict]]:
    out: dict[tuple[int, int], list[dict]] = {}
    with CSS_CSV.open(newline="") as fh:
        for r in csv.DictReader(fh):
            out.setdefault((int(r["J"]), int(r["L"])), []).append(
                {"n": int(r["N"]), "k": int(r["k"]), "d": int(r["d"])})
    for v in out.values():
        v.sort(key=lambda r: r["n"])
    return out


def smallest_n(points, d):
    """Smallest blocklength on this frontier reaching distance >= d."""
    ok = [n for n, v in points if v is not None and v >= d]
    return min(ok) if ok else None


def plotted_cells(f):
    """The cells a panel draws.

    Returns ``(curve, extra)``.  ``curve`` is the ``ub`` staircase of the cells
    left by :func:`halved_table.withhold_unproved`.  ``extra`` holds the cells of
    :func:`halved_table.certified_staircase` that are not on ``curve``; they are
    drawn as markers without a line.
    """
    curve = halved_table.staircase(halved_table.withhold_unproved(f))
    seen = {r["n"] for r in curve}
    extra = [r for r in halved_table.certified_staircase(f) if r["n"] not in seen]
    return curve, sorted(extra, key=lambda r: r["n"])


def readout(key, c, f):
    """The per-panel qubit saving, or None if it is undefined.

    Quoted at the largest CSS-attained distance the halved lower bound also
    reaches.  Returns None when the family has no CSS frontier, no proved
    floor, or no CSS distance at or below the best halved lower bound.
    """
    if not c:
        return None
    cp = [(r["n"], r["d"]) for r in c]
    fu = [(r["n"], r["ub"]) for r in f]
    fl = [(r["n"], r["lb"]) for r in f if r["lb"] is not None]
    if not fl:
        return None
    # d0 is a distance attained by a CSS frontier point.
    attained = [v for _, v in cp if v <= max(v for _, v in fl)]
    if not attained:
        return None
    d0 = max(attained)
    nc, nf = smallest_n(cp, d0), smallest_n(fl, d0)
    # The same readout with the halved upper bound.
    dw = max(v for _, v in cp if v <= max(v for _, v in fu))
    nfw, ncw = smallest_n(fu, dw), smallest_n(cp, dw)
    if None in (nc, nf, nfw, ncw):
        return None
    return {"JL": key, "d": d0, "n_css": nc, "n_fold": nf, "ratio": nc / nf,
            "d_wit": dw, "n_fold_wit": nfw, "ratio_wit": ncw / nfw}


def panel(ax, key, css, fold):
    J, L = key
    ax.set_xlim(0, XMAX)
    ax.set_ylim(0, YMAX)
    ax.xaxis.set_major_locator(MultipleLocator(200))
    ax.xaxis.set_minor_locator(MultipleLocator(100))
    ax.yaxis.set_major_locator(MultipleLocator(6))
    ax.yaxis.set_minor_locator(MultipleLocator(2))
    paper_style.apply_grid(ax)
    ax.set_title(rf"$(J,L)=({J},{L})$,  $R_{{\rm des}}={1 - 2 * J / L:.3f}$",
                 loc="left", pad=3)

    # A family with no CSS frontier draws only the halved curve.
    c = css.get(key, [])
    if c:
        ax.plot([r["n"] for r in c], [r["d"] for r in c], color=CSS_C, lw=paper_style.LINE_LW,
                zorder=3, solid_capstyle="round")
        ax.plot([r["n"] for r in c], [r["d"] for r in c], marker="s", ms=paper_style.MARKER_SIZE,
                ls="none", zorder=4, mec=CSS_C, mew=paper_style.AXES_LW, mfc=CSS_C)

    f = fold[key]
    d, extra = plotted_cells(f)
    ax.plot([r["n"] for r in d], [r["ub"] for r in d], color=FOLD_C, lw=paper_style.LINE_LW,
            zorder=3, solid_capstyle="round")
    for r in d + extra:
        ax.plot(r["n"], r["ub"], marker="o", ms=paper_style.MARKER_SIZE, ls="none", zorder=5,
                mec=FOLD_C, mew=paper_style.AXES_LW,
                mfc=FOLD_C if r["st"] == "exact" else "white")

    return readout(key, c, f)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", "--out", type=pathlib.Path,
                    default=REPO_ROOT / "generated/halved_vs_css_matched.pdf")
    a = ap.parse_args(argv)
    a.out.parent.mkdir(parents=True, exist_ok=True)

    css, fold = load_css(), halved_table.by_family()
    paper_style.use_paper_style()
    fig, axes = paper_style.text_figure(3.9, nrows=2, ncols=4,
                                        sharex=True, sharey=True)

    summary = []
    for row, keys in enumerate(GRID):
        for col, key in enumerate(keys):
            s = panel(axes[row][col], key, css, fold)
            if s:
                summary.append(s)
    for ax in axes[1]:
        ax.set_xlabel("block length $n$")
    for ax in axes[:, 0]:
        ax.set_ylabel("distance $d$")

    handles = [
        Line2D([0], [0], color=CSS_C, lw=paper_style.LINE_LW, marker="s", ms=paper_style.MARKER_SIZE, mfc=CSS_C,
               label="CPM-PP, exact $d$"),
        Line2D([0], [0], color=FOLD_C, lw=paper_style.LINE_LW, marker="o", ms=paper_style.MARKER_SIZE, mfc=FOLD_C,
               label="halved CPM-PP, certified exact"),
        Line2D([0], [0], color=FOLD_C, lw=0, marker="o", ms=paper_style.MARKER_SIZE, mfc="white",
               mew=paper_style.AXES_LW, label="halved CPM-PP, upper bound only"),
    ]
    paper_style.below_legend(
        fig, handles, [h.get_label() for h in handles], ncol=3,
        y=0.005, handlelength=1.8, columnspacing=2.2, handletextpad=0.5)
    fig.tight_layout(pad=0.35, w_pad=1.1, rect=(0, 0.075, 1, 1))
    paper_style.save(fig, a.out)
    paper_style.save(fig, a.out.with_suffix(".png"), dpi=300)

    print(f"wrote {a.out.name} and {a.out.with_suffix('.png').name}")
    print(f"{'(J,L)':>8} | {'certified: d':>12} {'n_CSS':>6} {'n_fold':>7} {'ratio':>6}"
          f" | {'witness: d':>10} {'n_fold':>7} {'ratio':>6}")
    for s in summary:
        print(f"{s['JL']!s:>8} | {s['d']:>12} {s['n_css']:>6} {s['n_fold']:>7} "
              f"{s['ratio']:>5.2f}x | {s['d_wit']:>10} {s['n_fold_wit']:>7} "
              f"{s['ratio_wit']:>5.2f}x")
    for tag, kk in (("certified", "ratio"), ("witness", "ratio_wit")):
        r = sorted(x[kk] for x in summary)
        print(f"  {tag}: median {statistics.median(r):.2f}x, range "
              f"{r[0]:.2f}-{r[-1]:.2f}x over {len(r)} matched families")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
