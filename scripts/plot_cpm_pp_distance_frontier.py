#!/usr/bin/env python3
"""Reproduce the CPM-PP distance-frontier figure from a PP-site snapshot."""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict, dataclass
from fractions import Fraction
from html.parser import HTMLParser
import json
from pathlib import Path
import re

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import paper_style

REPO_ROOT = Path(__file__).resolve().parents[1]


DELTA = {
    (3, 8): 0.00811771,
    (3, 10): 0.00378517,
    (3, 12): 0.00206334,
    (3, 14): 0.00124652,
    (4, 10): 0.03694504,
    (4, 12): 0.02431862,
    (4, 14): 0.01720717,
    (4, 16): 0.01281199,
}

# Colour per block-column count L, from the shared palette.  (3,12) and (4,16)
# have the same colours in the fixed-rate comparison.
COLORS = {
    8: paper_style.BLUE,
    10: paper_style.ORANGE,
    12: paper_style.GREEN,
    14: paper_style.VERMILION,
    16: paper_style.PURPLE,
}

MARKERS = {8: "o", 10: "s", 12: "^", 14: "D", 16: "P"}

# Page-wide float, two panels.  The canvas grows later by the height of the
# shared key, so this is the height of the plotting area alone.
PANEL_HEIGHT = 3.0


def design_rate(J: int, L: int) -> Fraction:
    return Fraction(L - 2 * J, L)


def format_design_rate(J: int, L: int) -> str:
    return f"{float(design_rate(J, L)):.3f}"


@dataclass(frozen=True)
class Code:
    N: int
    k: int
    d: int
    J: int
    L: int
    P: int
    girth: int
    construction: str
    source_set: str


@dataclass(frozen=True)
class DistanceBound:
    instance: str
    N: int
    k: int
    J: int
    L: int
    P: int
    girth: int
    d_lower: int
    d_upper: int
    complete_exclusion_through: int


class CatalogueParser(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.in_table = False
        self.in_body = False
        self.row: dict | None = None
        self.cell: list[str] | None = None
        self.rows: list[dict] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        attributes = dict(attrs)
        if tag == "table" and attributes.get("id") == "verified-code-catalogue":
            self.in_table = True
        elif self.in_table and tag == "tbody":
            self.in_body = True
        elif self.in_body and tag == "tr":
            self.row = {"attrs": attributes, "classes": attributes.get("class", "").split(), "cells": []}
        elif self.row is not None and tag == "td":
            self.cell = []

    def handle_data(self, data: str) -> None:
        if self.cell is not None:
            self.cell.append(data)

    def handle_endtag(self, tag: str) -> None:
        if self.cell is not None and tag == "td":
            assert self.row is not None
            self.row["cells"].append("".join(self.cell).strip())
            self.cell = None
        elif self.row is not None and tag == "tr":
            self.rows.append(self.row)
            self.row = None
        elif self.in_body and tag == "tbody":
            self.in_body = False
        elif self.in_table and tag == "table":
            self.in_table = False


def numbers(text: str) -> list[int]:
    return [int(value) for value in re.findall(r"\d+", text)]


def parse_graph_only_codes(html: str) -> list[Code]:
    match = re.search(r"const\s+girthFourGraphCodes\s*=\s*\[(.*?)\]\s*\.map", html, re.S)
    if not match:
        raise ValueError("girthFourGraphCodes array not found")
    result = []
    for row in re.findall(r"\[\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*\]", match.group(1)):
        N, k, d, J, L, P = map(int, row)
        result.append(Code(N, k, d, J, L, P, 4, "CPM-PP", "girth-4 graph-only set"))
    return result


def parse_catalogue_codes(html: str) -> list[Code]:
    parser = CatalogueParser()
    parser.feed(html)
    result = []
    for row in parser.rows:
        cells = row["cells"]
        if len(cells) < 6:
            continue
        parameters = numbers(cells[0])[:3]
        regularity = numbers(cells[2])[:2]
        if len(parameters) < 3 or len(regularity) < 2:
            continue
        N, k, displayed_d = parameters
        J, L = regularity
        attrs = row["attrs"]
        exact = attrs.get("data-distance-exact", "true") != "false"
        if not exact:
            continue
        construction = attrs.get("data-construction") or (
            "GPM-PP" if "gpm-frontier" in row["classes"] else "CPM-PP"
        )
        if "CPM-PP" not in construction:
            continue
        d = int(attrs.get("data-distance-lower", displayed_d))
        P_values = numbers(cells[3])
        girth_values = numbers(cells[1])
        if not P_values or not girth_values:
            raise ValueError(f"Could not parse P or girth for [[{N},{k},{d}]]")
        result.append(Code(N, k, d, J, L, P_values[0], girth_values[0], construction, "verified catalogue"))
    return result


def pareto_frontier(codes: list[Code]) -> list[Code]:
    frontier = []
    for code in codes:
        dominated = any(
            other.J == code.J
            and other.L == code.L
            and other.N <= code.N
            and other.d >= code.d
            and (other.N < code.N or other.d > code.d)
            for other in codes
        )
        if not dominated:
            frontier.append(code)
    return sorted(frontier, key=lambda code: (code.J, code.L, code.N, code.d))


def load_distance_bounds(path: Path) -> list[DistanceBound]:
    payload = json.loads(path.read_text())
    result = []
    for row in payload["records"]:
        if row["distance_exact"]:
            continue
        result.append(
            DistanceBound(
                instance=row["instance"],
                N=row["n"],
                k=row["k"],
                J=row["J"],
                L=row["L"],
                P=row["P"],
                girth=row["girth"],
                d_lower=row["distance_lower"],
                d_upper=row["distance_upper"],
                complete_exclusion_through=row["complete_exclusion_through"],
            )
        )
    return result


def load_supplemental_codes(path: Path | None) -> list[Code]:
    """Load exact CPM-PP records that are not in the site snapshot."""
    if path is None:
        return []
    payload = json.loads(path.read_text())
    result = []
    for row in payload["records"]:
        if not row["distance_exact"]:
            raise ValueError(f"Expected an exact supplemental record: {row['instance']}")
        result.append(
            Code(
                N=row["n"], k=row["k"], d=row["distance"],
                J=row["J"], L=row["L"], P=row["P"], girth=row["girth"],
                construction="CPM-PP", source_set=row["source_set"],
            )
        )
    return result


def write_outputs(
    codes: list[Code], exact_off_frontier: list[Code],
    bounds: list[DistanceBound], output_dir: Path,
    source: Path, bounds_sources: list[Path], supplemental_sources: list[Path],
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = output_dir / "cpm_pp_distance_frontier.csv"
    with csv_path.open("w", newline="") as handle:
        # LF line endings (the csv default is CRLF).
        writer = csv.DictWriter(
            handle,
            fieldnames=[*asdict(codes[0]).keys(), "R_des", "delta_JL", "N_delta_JL"],
            lineterminator="\n",
        )
        writer.writeheader()
        for code in codes:
            row = asdict(code)
            row["R_des"] = format_design_rate(code.J, code.L)
            row["delta_JL"] = f"{DELTA[(code.J, code.L)]:.8f}"
            row["N_delta_JL"] = f"{code.N * DELTA[(code.J, code.L)]:.8f}"
            writer.writerow(row)

    off_csv_path = output_dir / "cpm_pp_distance_exact_off_frontier.csv"
    with off_csv_path.open("w", newline="") as handle:
        # LF line endings (the csv default is CRLF).
        writer = csv.DictWriter(
            handle,
            fieldnames=[*asdict(codes[0]).keys(), "R_des", "delta_JL", "N_delta_JL"],
            lineterminator="\n",
        )
        writer.writeheader()
        for code in exact_off_frontier:
            row = asdict(code)
            row["R_des"] = format_design_rate(code.J, code.L)
            row["delta_JL"] = f"{DELTA[(code.J, code.L)]:.8f}"
            row["N_delta_JL"] = f"{code.N * DELTA[(code.J, code.L)]:.8f}"
            writer.writerow(row)

    bounds_csv_path = output_dir / "cpm_pp_distance_bounds.csv"
    with bounds_csv_path.open("w", newline="") as handle:
        # LF line endings (the csv default is CRLF).
        writer = csv.DictWriter(
            handle,
            fieldnames=[*asdict(bounds[0]).keys(), "R_des", "delta_JL", "N_delta_JL"],
            lineterminator="\n",
        )
        writer.writeheader()
        for bound in bounds:
            row = asdict(bound)
            row["R_des"] = format_design_rate(bound.J, bound.L)
            row["delta_JL"] = f"{DELTA[(bound.J, bound.L)]:.8f}"
            row["N_delta_JL"] = f"{bound.N * DELTA[(bound.J, bound.L)]:.8f}"
            writer.writerow(row)

    family_counts: dict[str, int] = {}
    for code in codes:
        key = f"({code.J},{code.L})"
        family_counts[key] = family_counts.get(key, 0) + 1
    manifest = {
        "source_file": str(source),
        "selection": "exact CPM-PP per-(J,L) (N,d) Pareto frontier",
        "bounds_source_files": [str(path) for path in bounds_sources],
        "supplemental_source_files": [str(path) for path in supplemental_sources],
        "bounds_interpretation": "Selected unresolved codes are plotted at proved lower endpoints with upward arrows and are not joined to the exact frontier.",
        "number_of_distance_intervals": len(bounds),
        "distance_intervals": [asdict(bound) for bound in bounds],
        "number_of_codes": len(codes),
        "number_of_exact_off_frontier_codes": len(exact_off_frontier),
        "exact_off_frontier_codes": [asdict(code) for code in exact_off_frontier],
        "family_counts": family_counts,
        "design_rates": {
            f"({J},{L})": format_design_rate(J, L) for (J, L) in DELTA
        },
        "delta_JL": {f"({J},{L})": value for (J, L), value in DELTA.items()},
        "N_range": [min(code.N for code in codes), max(code.N for code in codes)],
        "d_range": [min(code.d for code in codes), max(code.d for code in codes)],
        "girth_4_count": sum(code.girth == 4 for code in codes),
        "girth_at_least_6_count": sum(code.girth >= 6 for code in codes),
    }
    (output_dir / "cpm_pp_distance_frontier_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n"
    )


def plot(
    codes: list[Code], bounds: list[DistanceBound],
    exact_off_frontier: list[Code], output_dir: Path,
) -> None:
    paper_style.use_paper_style()
    fig, axes = paper_style.text_figure(PANEL_HEIGHT, ncols=2, sharey=True)
    panel_specs = {
        3: {"axis": axes[0], "xmax": 3300, "Ls": [8, 10, 12, 14], "title": r"(a) $J=3$"},
        4: {"axis": axes[1], "xmax": 1150, "Ls": [10, 12, 14, 16], "title": r"(b) $J=4$"},
    }

    for J, spec in panel_specs.items():
        axis = spec["axis"]
        axis.set_xlim(0, spec["xmax"])
        axis.set_ylim(0, 30)
        paper_style.apply_grid(axis)
        axis.set_title(spec["title"], loc="left", pad=3)
        axis.set_xlabel(r"Blocklength $n$")

        family_handles = []
        for L in spec["Ls"]:
            family = [code for code in codes if code.J == J and code.L == L]
            if not family:
                continue
            color = COLORS[L]
            marker = MARKERS[L]
            xs = [code.N for code in family]
            ys = [code.d for code in family]
            axis.plot(xs, ys, color=color, linewidth=paper_style.LINE_LW, zorder=3)
            for code in family:
                axis.plot(
                    code.N,
                    code.d,
                    marker=marker,
                    markersize=4.2,
                    linestyle="none",
                    markeredgewidth=0.8,
                    markeredgecolor=color,
                    markerfacecolor="white" if code.girth == 4 else color,
                    zorder=4,
                )
            xmax = spec["xmax"]
            ymax = min(28, DELTA[(J, L)] * xmax)
            xend = min(xmax, 28 / DELTA[(J, L)])
            axis.plot([0, xend], [0, ymax], color=color,
                      linewidth=paper_style.AXES_LW, linestyle=(0, (4, 2.4)),
                      alpha=0.9, zorder=1)
            family_handles.append(
                Line2D(
                    [0], [0], color=color, marker=marker,
                    markerfacecolor=color, markersize=4.2,
                    linewidth=paper_style.LINE_LW,
                    label=rf"${L},\ {format_design_rate(J, L)}$",
                )
            )

        for bound in [entry for entry in bounds if entry.J == J]:
            color = COLORS[bound.L]
            axis.plot(
                bound.N, bound.d_lower, marker=MARKERS[bound.L], markersize=5.0,
                linestyle="none", markeredgewidth=0.9,
                markeredgecolor=paper_style.INK, markerfacecolor=color, zorder=6,
            )
            axis.annotate(
                "", xy=(bound.N, bound.d_lower + 2.6),
                xytext=(bound.N, bound.d_lower + 0.45),
                arrowprops={"arrowstyle": "-|>", "color": paper_style.INK,
                            "linewidth": paper_style.AXES_LW},
                zorder=5,
            )

        # The listed exact off-frontier points are drawn; every other code is
        # drawn only if it is on the Pareto frontier.
        for code in [entry for entry in exact_off_frontier if entry.J == J]:
            color = COLORS[code.L]
            axis.plot(
                code.N, code.d, marker=MARKERS[code.L], markersize=5.0,
                linestyle="none", markeredgewidth=0.9,
                markeredgecolor=paper_style.INK, markerfacecolor=color, zorder=6,
            )
        axis.legend(
            handles=family_handles, title=r"$L,\ R_{\mathrm{des}}$",
            loc="upper left", frameon=False, ncol=2 if J == 3 else 1,
            handlelength=2.0, columnspacing=0.9,
        )

    axes[0].set_ylabel(r"Minimum distance $d$")
    style_handles = [
        Line2D([0], [0], color=paper_style.INK, linewidth=paper_style.LINE_LW,
               marker="o", markersize=4.0, label="exact frontier"),
        Line2D([0], [0], color=paper_style.MUTED, linewidth=paper_style.AXES_LW,
               linestyle=(0, (4, 2.4)), label=r"$d=n\delta_{J,L}$"),
        Line2D([0], [0], color=paper_style.MUTED, marker="o",
               markerfacecolor="white", markeredgewidth=0.8, linestyle="none",
               markersize=4.2, label="girth 4"),
        Line2D([0], [0], color=paper_style.MUTED, marker="o",
               markerfacecolor=paper_style.MUTED, linestyle="none",
               markersize=4.2, label=r"girth $\geq 6$"),
        Line2D([0], [0], color=paper_style.MUTED, marker="^",
               markeredgecolor=paper_style.INK, markerfacecolor=paper_style.MUTED,
               markeredgewidth=0.9, linestyle="none", markersize=4.6,
               label="exact off-frontier"),
        Line2D([0], [0], color=paper_style.INK, marker=r"$\uparrow$",
               linestyle="none", markersize=6.5, label="certified lower bound"),
    ]
    fig.tight_layout(pad=0.35, w_pad=1.2)
    key = paper_style.below_legend(
        fig, style_handles, [handle.get_label() for handle in style_handles],
        ncol=6, y=0.0, handlelength=1.7, columnspacing=0.8)

    # Grow the canvas height by the key's height; the width stays fixed.
    fig.canvas.draw()
    inches = key.get_window_extent().height / fig.dpi
    fig.set_size_inches(paper_style.TEXT_WIDTH, PANEL_HEIGHT + inches + 0.08)
    fig.canvas.draw()
    height = key.get_window_extent().transformed(fig.transFigure.inverted()).height
    fig.tight_layout(pad=0.35, w_pad=1.2, rect=(0, height + 0.02, 1, 1))

    output_dir.mkdir(parents=True, exist_ok=True)
    paper_style.save(fig, output_dir / "cpm_pp_distance_frontier.pdf")
    paper_style.save(fig, output_dir / "cpm_pp_distance_frontier.png", dpi=300)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path, help="Downloaded PP-site HTML snapshot")
    parser.add_argument(
        "--bounds-source", type=Path, required=True, action="append",
        help="Verified non-exact distance intervals; may be repeated",
    )
    parser.add_argument("--supplemental-source", type=Path, action="append", default=[],
                        help="Verified exact records absent from the site snapshot; may be repeated")
    # generated/, anchored at the repository rather than the cwd.
    parser.add_argument("--output-dir", type=Path, default=REPO_ROOT / "generated")
    # `make validate` regenerates the tables with this flag and compares them
    # with the tracked copies.
    parser.add_argument("--tables-only", action="store_true",
                        help="Write the CSV/JSON tables and skip the figure")
    args = parser.parse_args()
    html = args.source.read_text()
    candidates = (
        parse_graph_only_codes(html)
        + parse_catalogue_codes(html)
        + [code for path in args.supplemental_source for code in load_supplemental_codes(path)]
    )
    candidates = [code for code in candidates if (code.J, code.L) in DELTA and code.L <= 16]
    for code in candidates:
        if code.N != code.L * code.P:
            raise ValueError(f"N != L P for {code}")
    frontier = pareto_frontier(candidates)
    exact_off_frontier = sorted([
        code for code in candidates
        if code not in frontier and (code.J, code.L, code.N, code.d) in {
            (4, 12, 876, 22),
        }
    ], key=lambda code: (code.J, code.L, code.N, code.d))
    bounds = [
        bound
        for path in args.bounds_source
        for bound in load_distance_bounds(path)
    ]
    families = {(code.J, code.L) for code in frontier}
    if families != set(DELTA):
        raise ValueError(f"Unexpected family set: {sorted(families)}")
    if {(bound.J, bound.L) for bound in bounds} - set(DELTA):
        raise ValueError("A distance-bound family is missing its ensemble benchmark")
    if any(bound.N != bound.L * bound.P for bound in bounds):
        raise ValueError("N != L P in distance-bound input")
    write_outputs(
        frontier, exact_off_frontier, bounds, args.output_dir, args.source, args.bounds_source,
        args.supplemental_source,
    )
    if not args.tables_only:
        plot(frontier, bounds, exact_off_frontier, args.output_dir)


if __name__ == "__main__":
    main()
