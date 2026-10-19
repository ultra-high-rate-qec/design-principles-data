"""Shared matplotlib style for the Design Heuristics manuscript figures.

Every matplotlib figure in the manuscript uses this module.

Type: ``text.usetex`` with Computer Modern, the REVTeX body font.  Every string
passed to matplotlib is LaTeX source; use ``tex_escape`` for strings read from
data files.

Size: figures are authored at their printed width.  Use ``COLUMN_WIDTH`` with
``\\includegraphics[width=\\columnwidth]`` and ``TEXT_WIDTH`` with
``[width=\\textwidth]``.

Frame: a closed four-spine box with inward ticks.

Scripts take colours from the palette below by name.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("pdf")

import matplotlib.pyplot as plt  # noqa: E402

# --- geometry ---------------------------------------------------------------
# REVTeX 4-2 [aps,prx,reprint]: \columnwidth = 246 pt, \textwidth = 510 pt,
# body 10 pt.
COLUMN_WIDTH = 246.0 / 72.0  # 3.4167 in
TEXT_WIDTH = 510.0 / 72.0  # 7.0833 in

# --- type sizes, in points as printed ---------------------------------------
BASE_SIZE = 8.0
LABEL_SIZE = 8.0
TICK_SIZE = 7.5
LEGEND_SIZE = 7.0
ANNOT_SIZE = 7.0
PANEL_TITLE_SIZE = 7.5

# --- line weights -----------------------------------------------------------
AXES_LW = 0.7
LINE_LW = 1.1
MARKER_SIZE = 3.2
GRID_LW = 0.45
ERRORBAR_LW = 0.7

# --- palette ----------------------------------------------------------------
# Okabe-Ito.
INK = "#1a1a1a"
MUTED = "#6b6b68"
GRID = "#d5d8dd"

BLUE = "#0072b2"
VERMILION = "#d55e00"
GREEN = "#009e73"
PURPLE = "#7c3f98"
ORANGE = "#e69f00"
SKY = "#56b4e9"
MAGENTA = "#cc79a7"
YELLOW = "#f0e442"

CYCLE = [BLUE, VERMILION, GREEN, PURPLE, ORANGE, SKY, MAGENTA]

MARKERS = ["o", "s", "^", "D", "v", "P", "X"]

_PREAMBLE = r"\usepackage{amsmath}\usepackage{amssymb}"


def use_paper_style() -> None:
    """Install the manuscript style into the global rcParams."""
    plt.rcParams.update(
        {
            # -- type
            "text.usetex": True,
            "font.family": "serif",
            "font.serif": ["Computer Modern Roman"],
            "text.latex.preamble": _PREAMBLE,
            "font.size": BASE_SIZE,
            "axes.labelsize": LABEL_SIZE,
            "axes.titlesize": PANEL_TITLE_SIZE,
            "xtick.labelsize": TICK_SIZE,
            "ytick.labelsize": TICK_SIZE,
            "legend.fontsize": LEGEND_SIZE,
            "legend.title_fontsize": LEGEND_SIZE,
            # -- closed box, ticks inward on all four sides
            "axes.linewidth": AXES_LW,
            "axes.edgecolor": INK,
            "axes.labelcolor": INK,
            "text.color": INK,
            "axes.spines.top": True,
            "axes.spines.right": True,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
            "xtick.color": INK,
            "ytick.color": INK,
            "xtick.major.width": AXES_LW,
            "ytick.major.width": AXES_LW,
            "xtick.minor.width": AXES_LW * 0.75,
            "ytick.minor.width": AXES_LW * 0.75,
            "xtick.major.size": 3.0,
            "ytick.major.size": 3.0,
            "xtick.minor.size": 1.7,
            "ytick.minor.size": 1.7,
            # -- marks
            "lines.linewidth": LINE_LW,
            "lines.markersize": MARKER_SIZE,
            "lines.markeredgewidth": 0.7,
            "axes.prop_cycle": plt.cycler(color=CYCLE),
            # -- legend
            "legend.frameon": False,
            "legend.handlelength": 1.8,
            "legend.handletextpad": 0.5,
            "legend.labelspacing": 0.35,
            "legend.columnspacing": 1.0,
            "legend.borderaxespad": 0.5,
            # -- grid, off by default; scripts opt in via apply_grid
            "axes.grid": False,
            "grid.color": GRID,
            "grid.linewidth": GRID_LW,
            # -- output
            "figure.dpi": 400,
            "savefig.dpi": 400,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "savefig.bbox": None,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "pdf.compression": 6,
        }
    )


def column_figure(height: float, **kwargs):
    """A single-column figure, authored at the printed width."""
    return plt.subplots(figsize=(COLUMN_WIDTH, height), **kwargs)


def text_figure(height: float, **kwargs):
    """A full-width (two-column-spanning) figure, authored at the printed width."""
    return plt.subplots(figsize=(TEXT_WIDTH, height), **kwargs)


def boxed_legend(target, *args, **kwargs):
    """A legend in an opaque white box with a hairline edge, for placement over data."""
    kwargs.setdefault("frameon", True)
    kwargs.setdefault("framealpha", 1.0)
    kwargs.setdefault("facecolor", "white")
    kwargs.setdefault("edgecolor", GRID)
    kwargs.setdefault("borderpad", 0.4)
    legend = target.legend(*args, **kwargs)
    legend.get_frame().set_linewidth(AXES_LW * 0.7)
    legend.set_zorder(20)
    return legend


def below_legend(fig, handles, labels, ncol: int, y: float = 0.0, **kwargs):
    """One shared, frameless legend under the axes."""
    kwargs.setdefault("frameon", False)
    kwargs.setdefault("loc", "lower center")
    kwargs.setdefault("bbox_to_anchor", (0.5, y))
    return fig.legend(handles, labels, ncol=ncol, **kwargs)


def apply_grid(ax, axis: str = "both") -> None:
    """A light grid drawn behind the data."""
    ax.grid(True, axis=axis, color=GRID, linewidth=GRID_LW, zorder=0)
    ax.set_axisbelow(True)


_TEX_SPECIAL = {
    "\\": r"\textbackslash{}",
    "&": r"\&",
    "%": r"\%",
    "$": r"\$",
    "#": r"\#",
    "_": r"\_",
    "{": r"\{",
    "}": r"\}",
    "~": r"\textasciitilde{}",
    "^": r"\textasciicircum{}",
}


def tex_escape(text: str) -> str:
    """Escape a plain string for use as LaTeX source."""
    return "".join(_TEX_SPECIAL.get(ch, ch) for ch in text)


def save(fig, path, **kwargs) -> None:
    """Write the figure at its authored size.

    ``bbox_inches`` is not set by default, so the page size equals ``figsize``.
    """
    fig.savefig(path, **kwargs)
