#!/usr/bin/env python3
"""Rebuild the paper's current code-capacity FER scaling figure."""

from __future__ import annotations

import csv
import math
from pathlib import Path

import matplotlib
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm

matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]
CODES = ["qc_444_154_18", "j4_l12_p89_m0_l6", "j4_l12_p307_a29_v0"]
LABEL = {
    CODES[0]: r"$[[444,154,18]]$",
    CODES[1]: r"$[[1068,362,d\geq26]]$",
    CODES[2]: r"$[[3684,1234,24]]$",
}
# Blocklengths.  The two J=4, L=12 lifts are P=89 and P=307, so n = 12P.
NQ = {CODES[0]: 444, CODES[1]: 1068, CODES[2]: 3684}
COLOR = {CODES[0]: "#286aa6", CODES[1]: "#d97706", CODES[2]: "#657a20"}
MARKER = {CODES[0]: "o", CODES[1]: "s", CODES[2]: "^"}
# Finite-iteration (4,12) regular density-evolution threshold.
P_DE = 0.07814


def _nll(p50: float, sigma: float, p, frames, failures) -> float:
    """Binomial negative log-likelihood of FER(p) = Phi((p - p50)/sigma)."""
    f = np.clip(norm.cdf((p - p50) / sigma), 1e-15, 1 - 1e-15)
    return -float(np.sum(failures * np.log(f) + (frames - failures) * np.log1p(-f)))


def _fit_individual(series: dict) -> dict:
    """Per-code (p50, sigma), each code fitted on its own."""
    out = {}
    for code, (p, frames, failures) in series.items():
        r = minimize(lambda th: _nll(th[0], abs(th[1]), p, frames, failures),
                     [0.07, 0.01], method="Nelder-Mead",
                     options={"xatol": 1e-10, "fatol": 1e-10, "maxfev": 20000})
        out[code] = (float(r.x[0]), abs(float(r.x[1])))
    return out


def _fit_shared_sigma(series: dict, start: dict) -> tuple[float, dict]:
    """One alpha for all codes with sigma_n = alpha/sqrt(n); midpoints stay free.

    Not drawn; the appendix quotes its alpha.
    """
    codes = list(series)

    def nll(theta):
        alpha = abs(theta[0])
        return sum(_nll(p50, alpha / math.sqrt(NQ[c]), *series[c])
                   for c, p50 in zip(codes, theta[1:]))

    r = minimize(nll, [0.25] + [start[c][0] for c in codes], method="Nelder-Mead",
                 options={"xatol": 1e-10, "fatol": 1e-10, "maxfev": 40000})
    return abs(float(r.x[0])), {c: float(v) for c, v in zip(codes, r.x[1:])}


def _fit_alpha_at_threshold(series: dict, p50: float = P_DE) -> float:
    """One-parameter fit: every midpoint fixed at p50, sigma = alpha/sqrt(n).

    These curves are drawn dashed.
    """
    def nll(theta):
        alpha = abs(theta[0])
        return sum(_nll(p50, alpha / math.sqrt(NQ[c]), *series[c]) for c in series)

    r = minimize(nll, [0.25], method="Nelder-Mead",
                 options={"xatol": 1e-10, "fatol": 1e-10, "maxfev": 20000})
    return abs(float(r.x[0]))


def main() -> int:
    results = ROOT / "decoding/code_capacity"
    source = results / "fer_unified_decoder_points.csv"
    rows = [r for r in csv.DictReader(source.open()) if r["fully_postprocessed"] == "True"]
    deep = list(csv.DictReader((results / "deep_1e7_final_live_points.csv").open()))

    # The fits use the fully postprocessed points of both files.  Deep points
    # that are not fully postprocessed are drawn and excluded from the fits.
    fittable = [r for r in rows + deep if r["fully_postprocessed"] == "True"]
    series = {}
    for code in CODES:
        pts = [r for r in fittable if r["code"] == code]
        series[code] = (
            np.array([float(r["p"]) for r in pts]),
            np.array([float(r["frames"]) for r in pts]),
            np.array([float(r["final_failures"]) for r in pts]),
        )
    individual = _fit_individual(series)
    free_alpha, free_p50 = _fit_shared_sigma(series, individual)
    alpha = _fit_alpha_at_threshold(series)
    print("individual Gaussian fits:")
    for code in CODES:
        p50, sigma = individual[code]
        print(f"  {code:22s} n={NQ[code]:5d}  p50={p50:.5f}  sigma={sigma:.5f}  "
              f"sigma*sqrt(n)={sigma * math.sqrt(NQ[code]):.4f}")
    print(f"shared sigma, midpoints free:  alpha={free_alpha:.4f}")
    for code in CODES:
        print(f"  {code:22s} p50={free_p50[code]:.5f}  "
              f"sigma={free_alpha / math.sqrt(NQ[code]):.5f}")
    print(f"shared sigma, midpoints pinned at p_DE={P_DE}: alpha={alpha:.4f}  (drawn dashed)")
    for code in CODES:
        print(f"  {code:22s} sigma={alpha / math.sqrt(NQ[code]):.5f}")

    plt.rcParams.update({
        "font.size": 8.5, "axes.labelsize": 9, "axes.titlesize": 9.5,
        "legend.fontsize": 7.8, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    fig, ax = plt.subplots(figsize=(3.9, 3.3))
    grid = np.linspace(0.008, 0.092, 700)
    for code in CODES:
        points = sorted((r for r in rows if r["code"] == code), key=lambda r: float(r["p"]))
        x = [float(r["p"]) for r in points]
        y = [float(r["fer"]) for r in points]
        low = [float(r["ci95_low"]) for r in points]
        high = [float(r["ci95_high"]) for r in points]
        p50, sigma = individual[code]
        ax.plot(grid, norm.cdf((grid - p50) / sigma), color=COLOR[code], lw=1.2, zorder=2)
        ax.plot(grid, norm.cdf((grid - P_DE) / (alpha / math.sqrt(NQ[code]))),
                color=COLOR[code], lw=1.0, ls=(0, (3.2, 1.8)), alpha=0.95, zorder=2)
        ax.errorbar(
            x,
            y,
            yerr=[[a - b for a, b in zip(y, low)], [a - b for a, b in zip(high, y)]],
            fmt=MARKER[code],
            ms=3.4,
            color=COLOR[code],
            capsize=1.6,
            label=LABEL[code],
        )
        running = sorted((r for r in deep if r["code"] == code), key=lambda r: float(r["p"]))
        if running:
            xr = [float(r["p"]) for r in running]
            yr = [float(r["fer"]) for r in running]
            lr = [float(r["ci95_low"]) for r in running]
            hr = [float(r["ci95_high"]) for r in running]
            ax.errorbar(
                xr,
                yr,
                yerr=[[a - b for a, b in zip(yr, lr)], [a - b for a, b in zip(hr, yr)]],
                fmt=MARKER[code],
                ms=4.6,
                mfc="white",
                mec=COLOR[code],
                mew=1.0,
                ecolor=COLOR[code],
                capsize=1.6,
                alpha=0.9,
            )

    ax.set_yscale("log")
    ax.set_xlim(0.01, 0.09)
    ax.set_ylim(1e-8, 1)
    ax.axhline(1e-7, color="#6b7280", lw=0.8, ls="--")
    ax.axvline(P_DE, color="#6b7280", lw=1.0, ls=(0, (5, 3)))
    ax.text(P_DE - 0.0013, 2.4e-8, r"$p_{\mathrm{DE}}$", fontsize=7.5,
            color="#4b5563", ha="right")
    ax.text(0.0888, 1.3e-7, r"FER $=10^{-7}$", fontsize=6.6, color="#4b5563",
            ha="right")
    ax.set_xlabel(r"physical error probability $p$")
    ax.set_ylabel("full logical frame error rate (FER)")
    ax.grid(True, which="both", color="#d9dce1", lw=0.5)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, loc="upper left", handletextpad=0.4,
              labelspacing=0.25, borderaxespad=0.3)
    out = ROOT / "generated/cpm_pp_fer_scaling.pdf"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(pad=0.4)
    fig.savefig(out)
    print(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
