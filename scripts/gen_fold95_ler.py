#!/usr/bin/env python
"""Circuit-level memory error rate of the halved non-CSS ``fold95`` instance
and a d = 11 rotated surface code.

Single-column panel for the non-CSS section.  Block failure probability
``P_L = failures / shots`` against physical error rate, R = 20
syndrome-extraction rounds, converted to a per-logical-qubit, per-round rate

    eps = 1 - (1 - P_L)^(1 / (N_r k)),

the map used in Table II.  The point and both Poisson interval endpoints are
mapped.  Points with P_L > 0.1 are drawn open and excluded from both fits; this
applies to the p = 5e-3 point (P_L = 0.27).

Each shot is a memory experiment in one basis, X or Z, so the plotted P_L is
the shot-weighted average of the two per-basis rates.

The surface-code baseline is a d = 11 rotated surface code under the same noise
model, R = 20 and the same five error rates, decoded by belief-matching at the
Higgott-Breuckmann defaults.  ``N_r k`` is 440 for fold95 (k = 22) and 20 for
the surface code (k = 1).

The dotted guide has the distance-limited exponent ``floor((d+1)/2) = 6`` for
d = 11, with only the offset fitted to the surface series.  The dashed line is
fold95's own least-squares fit.

Error bars are exact Poisson 95 % intervals on failures / shots, as in
Table I.

Data: ``decoding/circuit_level/fold95.json`` and
``decoding/circuit_level/surface_d11.json``.  Styling
follows ``plot_families.py`` and ``gen_halved_frontier.py``; fold95's colour is
that of the J = 4 family (fold95 is J = 4, L = 10, P = 19).

Usage:  python scripts/gen_fold95_ler.py [-o generated/fold95_ler.pdf]
"""

from __future__ import annotations

import argparse
import json
import pathlib

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import LogLocator, NullFormatter
from scipy.stats import chi2

import paper_style

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
CIRCUIT_LEVEL = REPO_ROOT / "decoding/circuit_level"
DATA = CIRCUIT_LEVEL / "fold95.json"
SURFACE = CIRCUIT_LEVEL / "surface_d11.json"

# Colour of gen_halved_frontier.py's J = 4 family (fold95 is j4l10).
MAIN = "#9E2B2B"
SURF = paper_style.BLUE
INK = paper_style.INK
MUTED = paper_style.MUTED


# Table II's dilution: N_r syndrome-extraction rounds on a k = 22 block.
N_ROUNDS = 20
K_LOGICAL = 22
TRIALS = N_ROUNDS * K_LOGICAL  # 440
SURFACE_TRIALS = N_ROUNDS * 1  # 20

# Points with P_L above this are drawn open and excluded from both fits.
EPS_VALID_MAX_PL = 0.1

# Distance-limited exponent for d = 11: floor((d + 1) / 2).
DISTANCE_SLOPE = 6


def dilute(p_block: float, trials: int = TRIALS) -> float:
    """Block failure probability -> per logical qubit per round.

    ``1 - (1 - P_L)^(1/(N_r k))``, the map used in Table II.
    """
    return 1.0 - (1.0 - p_block) ** (1.0 / trials)


def poisson95(f: int, n: int) -> tuple[float, float]:
    """Exact Poisson 95 % interval on a rate f / n, as in Table I."""
    lo = chi2.ppf(0.025, 2 * f) / 2 if f > 0 else 0.0
    hi = chi2.ppf(0.975, 2 * f + 2) / 2
    return lo / n, hi / n


def load(path: pathlib.Path) -> list[tuple[float, float, int, int]]:
    """fold95 results as ``(p, P_L, failures, shots)``, sorted by p."""
    results = json.loads(path.read_text())["results"]
    return [(r["p"], r["P_L"], r["failures"], r["shots"]) for r in sorted(results, key=lambda r: r["p"])]


def load_surface(path: pathlib.Path) -> list[tuple[float, float, int, int]]:
    """Surface-code results as ``(p, P_L, failures, shots)``, sorted by p."""
    results = json.loads(path.read_text())["results"]
    return [(r["p"], r["P_L"], r["failures"], r["shots"]) for r in sorted(results, key=lambda r: r["p"])]


def draw(ax, pts, trials, color, marker, zorder=3):
    """One series with Poisson bars; open markers outside the eps guard."""
    xs = [p for p, *_ in pts]
    block = [b for _, b, *_ in pts]
    ys = [dilute(b, trials) for b in block]
    cis = [poisson95(f, n) for *_, f, n in pts]
    lo = [y - dilute(c[0], trials) for y, c in zip(ys, cis, strict=True)]
    hi = [dilute(c[1], trials) - y for y, c in zip(ys, cis, strict=True)]

    ax.errorbar(xs, ys, yerr=[lo, hi], fmt="-", elinewidth=paper_style.ERRORBAR_LW,
                capsize=1.6, color=color, lw=paper_style.LINE_LW, zorder=zorder)
    # Filled for P_L <= EPS_VALID_MAX_PL, open otherwise.
    for x, y, b in zip(xs, ys, block, strict=True):
        ok = b <= EPS_VALID_MAX_PL
        ax.plot([x], [y], marker=marker, ls="none", color=color,
                mfc=color if ok else "white", mec=color, mew=0.9,
                ms=paper_style.MARKER_SIZE, zorder=zorder + 1)
    return xs, ys, block


def guarded(xs, ys, block):
    """log10 of the points with P_L <= EPS_VALID_MAX_PL."""
    fx = np.log10([x for x, b in zip(xs, block, strict=True) if b <= EPS_VALID_MAX_PL])
    fy = np.log10([y for y, b in zip(ys, block, strict=True) if b <= EPS_VALID_MAX_PL])
    return fx, fy


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=pathlib.Path, default=DATA)
    ap.add_argument("--surface", type=pathlib.Path, default=SURFACE)
    ap.add_argument("-o", "--out", type=pathlib.Path,
                    default=REPO_ROOT / "generated/fold95_ler.pdf")
    a = ap.parse_args(argv)
    a.out.parent.mkdir(parents=True, exist_ok=True)

    prod = load(a.data)
    surf = load_surface(a.surface)

    paper_style.use_paper_style()
    fig, ax = paper_style.column_figure(2.7)

    xs_s, ys_s, blk_s = draw(ax, surf, SURFACE_TRIALS, SURF, "s", zorder=3)
    xs_f, ys_f, blk_f = draw(ax, prod, TRIALS, MAIN, "o", zorder=5)

    span = np.array([min(xs_f) * 0.75, max(xs_f) * 1.12])

    # Exponent fixed at floor((d+1)/2); offset fitted to the surface series.
    sx, sy = guarded(xs_s, ys_s, blk_s)
    fixed_intercept = float(np.mean(sy - DISTANCE_SLOPE * sx))
    ax.plot(span, 10 ** (fixed_intercept + DISTANCE_SLOPE * np.log10(span)),
            ls=(0, (1, 1.8)), lw=paper_style.LINE_LW * 0.8, color=INK, zorder=2)

    # fold95 least-squares fit.
    fx, fy = guarded(xs_f, ys_f, blk_f)
    slope, intercept = np.polyfit(fx, fy, 1)
    ax.plot(span, 10 ** (intercept + slope * np.log10(span)), ls=(0, (4, 2.2)),
            lw=paper_style.LINE_LW * 0.8, color=MAIN, alpha=0.75, zorder=2)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"physical error rate $p$ ($10^{-3}$)")
    ax.set_ylabel(r"$\varepsilon$ per logical qubit per round")
    ax.set_xlim(8.2e-4, 6.0e-3)
    # The data span less than one decade in p, so x ticks are set by hand.
    ax.set_xticks([1e-3, 2e-3, 3e-3, 4e-3, 5e-3])
    ax.set_xticklabels(["1", "2", "3", "4", "5"])
    ax.set_xticks([], minor=True)
    ax.set_ylim(1e-11, 5e-3)
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=15))
    ax.yaxis.set_minor_locator(
        LogLocator(base=10, subs=tuple(range(2, 10)), numticks=15)
    )
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.tick_params(which="minor", length=1.4)
    paper_style.apply_grid(ax, axis="y")

    ax.legend(
        handles=[
            Line2D([0], [0], color=MAIN, marker="o", ms=paper_style.MARKER_SIZE,
                   lw=paper_style.LINE_LW, label=r"fold95 $[[95,22,11]]$"),
            Line2D([0], [0], color=SURF, marker="s", ms=paper_style.MARKER_SIZE,
                   lw=paper_style.LINE_LW, label=r"surface $d{=}11$"),
            Line2D([0], [0], color=MAIN, ls=(0, (4, 2.2)), alpha=0.75,
                   lw=paper_style.LINE_LW * 0.8,
                   label=rf"fit, $p^{{{slope:.1f}}}$"),
            Line2D([0], [0], color=INK, ls=(0, (1, 1.8)),
                   lw=paper_style.LINE_LW * 0.8,
                   label=rf"$p^{{{DISTANCE_SLOPE}}}$, "
                         r"$\lfloor (d{+}1)/2 \rfloor$"),
        ],
        loc="lower right", borderaxespad=0.6, handletextpad=0.5, labelspacing=0.3,
    )

    fig.tight_layout(pad=0.3)
    paper_style.save(fig, a.out)

    surf_slope = float(np.polyfit(sx, sy, 1)[0])
    print(f"wrote {a.out}")
    print(f"  fold95  least-squares slope: {slope:.2f} over {len(fx)} guarded points")
    print(f"  surface least-squares slope: {surf_slope:.2f} "
          f"(distance-limited is {DISTANCE_SLOPE})")
    # fold95 slope over all points and over p <= 3e-3.
    for sub, name in ((prod, "all %d" % len(prod)),
                      ([r for r in prod if r[0] <= 3e-3], "sub-threshold")):
        cx = np.log10([r[0] for r in sub])
        cy = np.log10([dilute(r[1]) for r in sub])
        print(f"  fold95  cross-check slope over {name}: "
              f"{np.polyfit(cx, cy, 1)[0]:.2f}")
    for (p, block, f, n), y in zip(prod, ys_f, strict=True):
        cl, ch = poisson95(f, n)
        flag = "" if block <= EPS_VALID_MAX_PL else \
            "   (open: P_L > %.2f, excluded from fits)" % EPS_VALID_MAX_PL
        print(f"  fold95  p={p:<7g} N={n:>11,}  F={f:>4}  P_L={block:.3e}  "
              f"eps={y:.3e}  95% CI [{dilute(cl):.3e}, {dilute(ch):.3e}]{flag}")
    for (p, block, f, n), y in zip(surf, ys_s, strict=True):
        cl, ch = poisson95(f, n)
        print(f"  surface p={p:<7g} N={n:>11,}  F={f:>4}  P_L={block:.3e}  "
              f"eps={y:.3e}  95% CI [{dilute(cl, SURFACE_TRIALS):.3e}, "
              f"{dilute(ch, SURFACE_TRIALS):.3e}]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
