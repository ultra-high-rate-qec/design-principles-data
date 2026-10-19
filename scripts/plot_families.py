"""Plot kd^2/n against block length n for qLDPC code-construction families.

Reads ``code_families.csv`` (see build_dataset.py) and writes a single-column
figure through ``paper_style`` in one of three axis-scaling variants:

    --variant logx    log n, linear kd^2/n   (default)
    --variant loglog  log n, log kd^2/n
    --variant linear  linear both

Distance handling
-----------------
Sources report d as an exact value, a proven interval, or an upper bound only.
``--distance headline`` (default) uses d_hi, the value each code is named by in
its source.  ``--distance lower`` uses d_lo and drops codes with no proven
lower bound.  For example, the [[882,24,d]] lifted-product code with
18 <= d <= 24 has kd^2/n between 8.8 and 15.7.

Thinning
--------
By default each family is reduced to its kd^2/n frontier, the codes no shorter
member of the same family beats, and the survivors are joined by a line.
``--all-points`` plots every code.  A frontier ends at its last undominated
code; for example the abelian bicycle curve stops at n = 254 because the
[[254,28,<=20]] generalized-bicycle code dominates every longer member.

Palette: ``paper_style``'s Okabe-Ito hues, with marker shape as a secondary
encoding.  The two pair-partition families have the colours they carry in
Figs. 3, 4 and 11.
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import re

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.offsetbox import (
    AnchoredOffsetbox,
    DrawingArea,
    HPacker,
    TextArea,
    VPacker,
)

import paper_style
from halved_table import UNPLOTTED

HERE = pathlib.Path(__file__).resolve().parent
REPO_ROOT = HERE.parent
DATA = REPO_ROOT / "data/comparison/code_families.csv"
CPM_PP = REPO_ROOT / "data/cpm_pp_frontier/cpm_pp_distance_frontier.csv"

# Every series except the two pair-partition families of this work is drawn
# from published instances only; _check_literature_only() enforces this.  The
# comparison sets are those of Fig. 1 of arXiv:2607.27644 plus the families the
# manuscript's text discusses.
PP_FAMILIES = {"CPM pair-partition", "Halved non-CSS (this work)"}

# Display family -> (source families in the CSV, colour, marker).
#
# The generalized toric and 1D generalized-bicycle tables are the 2D and 1D
# halves of one paper's search, so they share a series.
#
# CSS pair-partition is blue and halved is vermilion, as in Figs. 3, 4 and 11.
FAMILIES = [
    (
        "Generalized toric/bicycle",
        ["Generalized toric (twisted torus)", "Generalized bicycle"],
        paper_style.SKY,
        "o",
    ),
    ("Bi/multivariate bicycle", ["Bivariate bicycle", "Multivariate bicycle"],
     paper_style.MAGENTA, "^"),
    ("Hypergraph product", ["Hypergraph product", "La-cross"], paper_style.PURPLE, "D"),
    # Lifted product is not drawn.  Its rows are in the CSV (Panteleev &
    # Kalachev's GHP codes and the QC-LP instances of Cain et al. 2603.28627
    # Ext. Data Tab. 2).  Inside n <= 1000 its published instances reduce to
    # the GHP code [[882,24,18-24]]; the QC-LP instances start at n = 1122.  To
    # draw it, add ("Lifted product", ["Lifted product"], paper_style.YELLOW, "v").
    # Mitten and ZSZ-LP are both non-abelian group lifts of a product code, as
    # a lifted product and as a balanced product, and share one series.
    ("ZSZ-LP/Mitten", ["Mitten (non-abelian LP)", "ZSZ-LP (non-abelian balanced product)"],
     paper_style.GREEN, "s"),
    # APM/Kasai is not drawn.  Its rows are in the CSV (the published
    # instances of Zhao et al. 2604.16209 Tab. A1 and Kasai 2601.08824
    # Sec. 6).  The smallest published instance is [[1152,580,<=12]].
    # To draw it, add ("APM/Kasai", ["APM/Kasai"], paper_style.YELLOW, "*") and
    # raise --xmax.
    # GALA (Yang, Duckering & Dua, arXiv:2608.07431): the four instances inside
    # this window that the paper's text attributes to its search, the self-dual
    # [[132,30,12]] and the rate-1/2 [[480,240,10]], [[672,336,12]],
    # [[720,360,12]].  Points in that paper's Fig. 4 that belong to Kasai or
    # Okada-Kasai baselines, such as [[1524,766,14]], are not included.  All
    # four GALA distances are exact.
    ("GALA", ["GALA"], paper_style.ORANGE, "X"),
    ("CPM-PP$^{*}$", ["CPM pair-partition"], paper_style.BLUE, "P"),
    ("Halved CPM-PP$^{*}$", ["Halved non-CSS (this work)"], paper_style.VERMILION, "h"),
]

# Topological baselines, drawn as horizontal reference lines and named in the
# legend beside the families.
# Rotated surface code [[d^2, 1, d]] -> kd^2/n = 1.
# Triangular 6.6.6 colour code [[(3d^2+1)/4, 1, d]] -> kd^2/n -> 4/3.
# The colour code line is drawn only on a log y-axis.
#
# The fourth field is the reference's check weight.  Under a weight band the
# colour code is dropped unless weight 6 is in the band.  The surface code line
# is always drawn.
REFERENCE_LINES = [
    (1.0, "surface code", "any", None),
    (4.0 / 3.0, "colour code", "log", 6),
]

INK = paper_style.INK
MUTED = paper_style.MUTED

# Alpha of the comparison families; this work's families are drawn at 1.0.
FADE = 0.55


def _is_ours(label: str) -> bool:
    """Whether a family label is one of this work's, by the asterisk it carries."""
    return "$^{*}$" in label

# Marker fill for check weight inside a --weight band, ascending weight to
# ascending fill.
_WEIGHT_FILLS = ("none", "bottom", "full")

# Height of the figure with the key inside the axes.  When the key moves below
# the axes the canvas grows by the key's height.
AXES_HEIGHT = 2.95


def cpm_pp_rows() -> list[dict]:
    """CPM pair-partition instances, read from the distance catalogue.

    The rows come from ``cpm_pp_distance_frontier.csv``, which also feeds the
    matched-(J, L) figure and the column-weight figure.  Every distance there
    is exact, so ``d_lo == d_hi``.  Check weight is the array's ``L``.

    27 of the 32 instances in the manuscript's catalogue table are in this
    file.  The other five are each dominated in kd^2/n by a shorter instance
    that is: [[530,216,12]] by [[276,98,14]], [[516,178,20]] by [[492,170,20]],
    and the (5, 10) codes [[110,8,12]], [[170,8,20]], [[190,8,18]] by
    [[84,34,6]] and [[132,50,8]].
    """
    with CPM_PP.open(newline="") as fh:
        return [
            {"family": "CPM pair-partition",
             "name": f"[[{r['N']},{r['k']},{r['d']}]]",
             "n": r["N"], "k": r["k"], "d_lo": r["d"], "d_hi": r["d"],
             "d_bound": "exact", "check_weight": r["L"],
             "source": "cpm_pp_distance_frontier.csv", "arxiv": "", "table": "",
             "origin": "this work", "note": f"(J,L)=({r['J']},{r['L']}) P={r['P']}"}
            for r in csv.DictReader(fh)
        ]


_TEMPLATE_SUFFIX = re.compile(r"^(?P<base>.*?)\s*(?P<template>\$\(\d+,\d+\)\$)$")


def _group_by_template(handles: list) -> list:
    """Group ``F $(3,8)$`` and ``F $(4,10)$`` under one base name, order kept.

    ``split_pair_partition`` names a split series by appending its template to
    the family label.  Returns ``[(base, [(template, handle), ...])]``, with
    ``template`` empty for a family that was not split.
    """
    groups: list = []
    index: dict = {}
    for handle in handles:
        match = _TEMPLATE_SUFFIX.match(handle.get_label())
        base = match.group("base") if match else handle.get_label()
        template = match.group("template") if match else ""
        if match and base in index:
            index[base].append((template, handle))
            continue
        entry = [(template, handle)]
        index[base] = entry
        groups.append((base, entry))
    return groups


def _handle_kwargs(handle) -> dict:
    """The Line2D settings a key swatch needs to look like its series."""
    kwargs = {
        "color": handle.get_color(),
        "linestyle": handle.get_linestyle(),
        "linewidth": handle.get_linewidth(),
        "marker": handle.get_marker(),
        "markersize": handle.get_markersize(),
        "markeredgecolor": handle.get_markeredgecolor(),
        "markeredgewidth": handle.get_markeredgewidth(),
        "fillstyle": handle.get_fillstyle(),
        "markerfacecolor": handle.get_markerfacecolor(),
        "markerfacecoloralt": handle.get_markerfacecoloralt(),
        "alpha": handle.get_alpha(),
    }
    # The swatch is a three-point segment with the marker on the middle point.
    kwargs["markevery"] = [1]
    return kwargs


def _sample(width: float, **line_kw):
    """One key swatch: a short line segment, with the series' marker on it."""
    area = DrawingArea(width, 6.0, 0.0, 0.0)
    mid = width / 2.0
    area.add_artist(Line2D([0.0, mid, width], [2.9, 2.9, 2.9], **line_kw))
    return area


def key_box(ax, rows: list[list[tuple]], loc: str):
    """The figure's key, hand-packed so one row can interleave swatches with text.

    A row reads, for example, ``check weight (o) 8 (d) 9 (*) 10``.

    ``rows`` is a list of rows; a row is a list of ``("t", str)`` text parts --
    optionally ``("t", str, textprops)`` to override the default ink -- and
    ``("m", line_kwargs)`` swatches, in the order they should read.
    """
    props = {"color": INK, "fontsize": paper_style.LEGEND_SIZE}
    packed = []
    for row in rows:
        parts = []
        for part in row:
            kind, value = part[0], part[1]
            if kind == "t":
                parts.append(TextArea(value, textprops={**props, **(
                    part[2] if len(part) > 2 else {})}))
            else:
                kwargs = dict(value)
                parts.append(_sample(kwargs.pop("width", 11.0), **kwargs))
        packed.append(HPacker(children=parts, align="center", pad=0.0, sep=2.5))
    box = AnchoredOffsetbox(
        loc=loc, child=VPacker(children=packed, align="left", pad=0.0, sep=2.1),
        pad=0.35, borderpad=0.45, frameon=True,
        bbox_to_anchor=(0.0, 0.0, 1.0, 1.0), bbox_transform=ax.transAxes,
    )
    box.patch.set(facecolor="white", edgecolor=paper_style.GRID,
                  linewidth=paper_style.AXES_LW * 0.7)
    box.set_zorder(20)
    ax.add_artist(box)
    return box


def template_of(row: dict) -> tuple[int, int] | None:
    """The $(J, L)$ pair-partition template a row was built from, if it has one.

    The CSS rows carry it in the ``note`` that ``cpm_pp_rows()`` writes, the
    halved rows in the ``name`` (``fold_j3l8_P12``).
    """
    match = re.search(r"\(J,L\)=\((\d+),(\d+)\)", row.get("note", ""))
    if match:
        return int(match.group(1)), int(match.group(2))
    match = re.match(r"fold_j(\d+)l(\d+)_", row.get("name", ""))
    if match:
        return int(match.group(1)), int(match.group(2))
    return None


def split_pair_partition(rows: list[dict], families: list, keep: list[tuple[int, int]]):
    """Draw each kept pair-partition template as its own series.

    Each template in ``keep`` becomes its own series with its own frontier.
    Rows of other templates are dropped.

    Returns the rewritten rows and the matching family list.  Call it after
    ``load()``, whose literature-only check uses the original family names.
    """
    keep = [tuple(t) for t in keep]
    out, split_names = [], {}
    for row in rows:
        if row["family"] not in PP_FAMILIES:
            out.append(row)
            continue
        template = template_of(row)
        if template is None:
            raise ValueError(
                f"cannot read a (J,L) template from pair-partition row {row['name']!r} "
                f"(note {row['note']!r}); --split-templates needs one for every row of "
                f"{sorted(PP_FAMILIES)}"
            )
        if template not in keep:
            continue
        name = f"{row['family']} {template}"
        split_names.setdefault((row["family"], template), name)
        out.append({**row, "family": name})

    new_families = []
    for label, sources, colour, marker in families:
        if not any(s in PP_FAMILIES for s in sources):
            new_families.append((label, sources, colour, marker))
            continue
        for template in keep:
            names = [split_names[(s, template)] for s in sources
                     if (s, template) in split_names]
            if names:
                new_families.append(
                    (rf"{label} $({template[0]},{template[1]})$", names, colour, marker))
    return out, new_families


def _check_literature_only(rows: list[dict]) -> None:
    """Reject this-work instances inside a comparison family.

    Every plotted family outside ``PP_FAMILIES`` must have ``origin ==
    "literature"`` on all its rows.
    """
    plotted = {f for _, sources, _, _ in FAMILIES for f in sources}
    offenders = sorted(
        {r["family"] for r in rows
         if r["family"] in plotted
         and r["family"] not in PP_FAMILIES
         and r["origin"] != "literature"}
    )
    if offenders:
        raise ValueError(
            "comparison series must draw published instances only, but these "
            f"carry non-literature rows: {offenders}.  Drop them from FAMILIES, "
            "or split the this-work instances into their own '(this work)' family."
        )


IMAGE_EXTENSIONS = ("pdf", "png")


def output_paths(stem: pathlib.Path,
                 extensions: tuple[str, ...] = IMAGE_EXTENSIONS) -> list[pathlib.Path]:
    """One path per format, appending to the stem rather than cutting it back.

    A stem such as ``..._g1.5`` keeps its ``.5``.  Only an image extension is
    dropped, so ``--out x.pdf`` writes ``x.pdf`` and ``x.png``.
    """
    name = stem.name
    if name.endswith(tuple(f".{ext}" for ext in extensions)):
        name = name.rsplit(".", 1)[0]
    return [stem.parent / f"{name}.{ext}" for ext in extensions]


def load(distance: str, drop_duplicates: bool, weight: int | None = None,
         xmax: int | None = None) -> list[dict]:
    with DATA.open() as fh:
        rows = list(csv.DictReader(fh))
    rows = [r for r in rows if r["family"] != "CPM pair-partition"] + cpm_pp_rows()
    rows = [r for r in rows if r.get("name") not in UNPLOTTED]
    _check_literature_only(rows)

    out = []
    for r in rows:
        # Weight band: keep codes whose per-check row weight `check_weight` is
        # within 1 of `weight` (see README).
        if weight is not None and abs(int(r["check_weight"]) - weight) > 1:
            continue
        # The 1D generalized-bicycle table flags codes whose parameters are
        # identical to the 2D optimum.
        if drop_duplicates and r["note"] == "matches 2D optimum":
            continue
        d = r["d_lo"] if distance == "lower" else r["d_hi"]
        if not d:
            continue
        n, k, d = int(r["n"]), int(r["k"]), int(d)
        # xmax filters the data before the frontiers are computed.
        if xmax is not None and n > xmax:
            continue
        out.append({**r, "n": n, "k": k, "d": d, "fom": k * d * d / n})
    return out


def thin_frontier(points: list[dict], min_gain: float) -> list[dict]:
    """Drop frontier points that improve kd^2/n by less than ``min_gain``.

    A point is kept if its kd^2/n is at least ``min_gain`` times that of the
    last kept point.  The first and last points of every family are always
    kept.
    """
    if min_gain <= 1.0 or len(points) <= 2:
        return points
    ordered = sorted(points, key=lambda r: r["n"])
    kept = [ordered[0]]
    for q in ordered[1:-1]:
        if q["fom"] >= kept[-1]["fom"] * min_gain:
            kept.append(q)
    kept.append(ordered[-1])
    return kept


def frontier(points: list[dict]) -> list[dict]:
    """Keep the kd^2/n staircase: points no shorter code in the same family beats.

    A point survives if no other point of the family has n' <= n and fom' >= fom
    (strictly better in at least one).
    """
    kept = []
    for p in points:
        dominated = any(
            q["n"] <= p["n"] and q["fom"] >= p["fom"] and (q["n"] < p["n"] or q["fom"] > p["fom"])
            for q in points
        )
        if not dominated:
            kept.append(p)
    # Ties (same n and fom) survive the test together; keep one of each.
    seen, unique = set(), []
    for p in sorted(kept, key=lambda r: r["n"]):
        key = (p["n"], p["fom"])
        if key not in seen:
            seen.add(key)
            unique.append(p)
    return unique


def draw_panel(
    ax,
    rows: list[dict],
    variant: str,
    title: str | None,
    thin: bool,
    min_gain: float = 1.0,
    weight: int | None = None,
    mark_weight: bool = False,
    families: list | None = None,
    headroom: float | None = None,
) -> dict:
    """Draw one family comparison onto ``ax``.

    Used by the single-column figure and the two-panel figure.

    Returns the handles, the check weights present, the fill assigned to each,
    and the drawn rows.  The key is placed by the caller after layout.
    """
    families = FAMILIES if families is None else families
    log_y = variant == "loglog"

    # Reference lines, unlabelled; the caption names them.
    for value, _label, needs, ref_weight in REFERENCE_LINES:
        if needs == "log" and not log_y:
            continue
        if weight is not None and ref_weight is not None and abs(ref_weight - weight) > 1:
            continue
        ax.axhline(value, color=MUTED, lw=paper_style.AXES_LW, ls=(0, (4, 2)), zorder=1)

    drawn = [(label, sources, colour, marker) for label, sources, colour, marker in families
             if any(r["family"] in sources for r in rows)]
    weights = sorted({int(r["check_weight"]) for r in rows}) if mark_weight else []
    if len(weights) > len(_WEIGHT_FILLS):
        raise ValueError(
            f"--mark-weight encodes at most {len(_WEIGHT_FILLS)} check weights as marker "
            f"fills, but the selection holds {len(weights)}: {weights}. Pass --weight to "
            "restrict to a band (a band spans three values)."
        )
    fill_of = dict(zip(weights, _WEIGHT_FILLS, strict=False))

    handles = []
    drawn_rows: list[dict] = []
    top = 0.0
    for label, sources, colour, marker in drawn:
        pts = [r for r in rows if r["family"] in sources]
        if thin:
            pts = thin_frontier(frontier(pts), min_gain)
        pts.sort(key=lambda r: r["n"])
        drawn_rows.extend(pts)
        top = max(top, max(p["fom"] for p in pts))
        # Comparison families are drawn at alpha FADE; this work's families at
        # full alpha, full line weight and a slightly larger marker.
        ours = _is_ours(label)
        alpha = 1.0 if ours else FADE
        common = dict(marker=marker,
                      # Larger markers when fill encodes check weight.
                      markersize=(4.4 if mark_weight else paper_style.MARKER_SIZE)
                      + (0.4 if ours else 0.0),
                      color=colour, markeredgecolor=colour,
                      markeredgewidth=0.8, alpha=alpha)
        ax.plot([p["n"] for p in pts], [p["fom"] for p in pts],
                color=colour,
                lw=(paper_style.LINE_LW * (1.0 if ours else 0.85)) if thin else 0,
                ls="-" if thin else "none", solid_capstyle="round",
                marker="none", alpha=alpha, zorder=5 if ours else 3)
        groups = ([(fill_of[w], [p for p in pts if int(p["check_weight"]) == w])
                   for w in weights] if mark_weight else [("full", pts)])
        for fill, sub in groups:
            if not sub:
                continue
            ax.plot([p["n"] for p in sub], [p["fom"] for p in sub], ls="none",
                    fillstyle=fill, markerfacecolor=colour,
                    markerfacecoloralt="white", zorder=6 if ours else 4,
                    **common)
        # A series at a single check weight shows that weight's fill in the key.
        weights_here = {int(p["check_weight"]) for p in pts}
        key_fill = (fill_of[weights_here.pop()]
                    if mark_weight and len(weights_here) == 1 else "full")
        handles.append(Line2D([0], [0],
                              lw=(paper_style.LINE_LW * (1.0 if ours else 0.85))
                              if thin else 0,
                              ls="-" if thin else "none", label=label,
                              fillstyle=key_fill, markerfacecolor=colour,
                              markerfacecoloralt="white", **common))

    ax.set_xlabel("block length $n$")
    ax.set_ylabel(r"$kd^{2}/n$")
    if variant in ("logx", "loglog"):
        ax.set_xscale("log")
    if log_y:
        ax.set_yscale("log")

    if not log_y and top > 0:
        # Headroom above the tallest drawn point.
        if headroom is None:
            headroom = 1.16 if mark_weight else 1.22
        ax.set_ylim(0, top * headroom)
    paper_style.apply_grid(ax)
    if title:
        ax.set_title(title, loc="left", pad=3)
    return {"handles": handles, "weights": weights, "fill_of": fill_of,
            "drawn_rows": drawn_rows}


def family_rows(handles) -> list:
    """Key rows: every swatch for a family, then its name once.

    The (J, L) template of each swatch is not printed.  If any family carries
    the asterisk, a last row reads "*this work".
    """
    groups = _group_by_template(handles)
    rows = [[("m", _handle_kwargs(handle)) for _, handle in group] + [("t", base)]
            for base, group in groups]
    if any(_is_ours(base) for base, _ in groups):
        rows.append([("t", r"$^{*}$this work", {"color": MUTED})])
    return rows


def check_weight_row(weights, fill_of) -> list:
    """The check-weight fills as one row, placed as a separate strip."""
    row = [("t", "check weight")]
    for w in weights:
        row += [("m", {"width": 5.0, "linestyle": "none", "marker": "o",
                       "markersize": 4.2, "color": MUTED, "markevery": [1],
                       "markeredgecolor": MUTED, "markeredgewidth": 0.8,
                       "fillstyle": fill_of[w], "markerfacecolor": MUTED,
                       "markerfacecoloralt": "white"}),
                ("t", str(w))]
    return row


def place_key(fig, ax, panel: dict, weight: int | None, mark_weight: bool):
    """Put the family key, and any check-weight strip, inside ``ax``.

    Returns ``(box, strip, fewest_hidden)``; ``box`` is None when no corner was
    clear, which is the caller's signal to move the key out of the axes.
    """
    handles = panel["handles"]
    weights = panel["weights"]
    fill_of = panel["fill_of"]

    rows = family_rows(handles)
    weight_row = check_weight_row(weights, fill_of) if mark_weight else None

    # Corners are tried in order and the first that hides no point is used.
    family_corners = (["lower right", "upper left", "upper center", "lower left"]
                      if mark_weight else
                      ["upper left", "lower right", "upper center", "lower left"])
    box, best = _place(fig, ax, rows, family_corners)
    strip = None
    if weight_row is not None and box is not None:
        strip, _ = _place(fig, ax, [weight_row],
                          ["upper center", "upper right", "upper left", "lower left"],
                          avoid=box)
        if strip is None:
            box.remove()
            box = None

    return box, strip, best


def make_figure(
    rows: list[dict],
    variant: str,
    title: str | None,
    thin: bool,
    min_gain: float = 1.0,
    weight: int | None = None,
    mark_weight: bool = False,
    families: list | None = None,
) -> plt.Figure:
    """One comparison, one column-width figure."""
    paper_style.use_paper_style()
    fig, ax = paper_style.column_figure(AXES_HEIGHT)
    panel = draw_panel(ax, rows, variant, title, thin, min_gain, weight,
                       mark_weight, families)
    fig.tight_layout(pad=0.35)
    box, _strip, best = place_key(fig, ax, panel, weight, mark_weight)

    if box is None:
        handles = panel["handles"]
        key = paper_style.below_legend(
            fig, handles, [h.get_label() for h in handles], ncol=2, y=0.0,
            handletextpad=0.4, columnspacing=0.9, labelspacing=0.28, handlelength=1.5,
        )
        if mark_weight:
            key.set_title(f"check weight {weight - 1}--{weight + 1}")
            key.get_title().set_color(INK)
        # Grow the canvas height by the key's height; the width stays fixed.
        fig.canvas.draw()
        inches = key.get_window_extent().height / fig.dpi
        fig.set_size_inches(paper_style.COLUMN_WIDTH, AXES_HEIGHT + inches + 0.1)
        fig.canvas.draw()
        height = key.get_window_extent().transformed(fig.transFigure.inverted()).height
        fig.tight_layout(pad=0.35, rect=(0, height + 0.02, 1, 1))
        print(f"key moved below the axes: no corner was clear "
              f"(best hid {best} point(s))")

    return fig


def _place(fig, ax, rows, corners, avoid=None):
    """Put a key box in the first corner where it hides nothing.

    Returns ``(box, fewest_hidden)``, and ``(None, fewest_hidden)`` if every
    corner covered data -- or, when ``avoid`` is given, overlapped that box.
    """
    box, fewest = None, None
    for loc in corners:
        candidate = key_box(ax, rows, loc)
        hidden = len(_points_under(fig, ax, candidate))
        if avoid is not None:
            fig.canvas.draw()
            if candidate.get_window_extent().overlaps(avoid.get_window_extent()):
                hidden += 1
        if fewest is None or hidden < fewest:
            fewest = hidden
        if hidden == 0:
            print(f"    key placed {loc} inside the axes")
            return candidate, 0
        candidate.remove()
    return box, fewest


def _points_under(fig, ax, *keys, pad_pt: float = 2.5) -> list:
    """Drawn points any of the opaque key boxes hides, in data coordinates.

    The test is in display space, after layout, with the box padded by
    ``pad_pt``.
    """
    fig.canvas.draw()
    boxes = [k.get_window_extent().padded(pad_pt) for k in keys if k is not None]
    hidden = []
    for line in ax.get_lines():
        if line.get_marker() in ("none", "None", "", None):
            continue
        for x, y in ax.transData.transform(line.get_xydata()):
            if any(box.contains(x, y) for box in boxes):
                hidden.append(ax.transData.inverted().transform((x, y)))
    return hidden


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="logx", choices=["logx", "loglog", "linear"])
    ap.add_argument("--distance", default="headline", choices=["headline", "lower"])
    ap.add_argument(
        "--keep-duplicates",
        action="store_true",
        help="keep 1D GB codes whose parameters repeat the 2D optimum",
    )
    ap.add_argument(
        "--all-points",
        action="store_true",
        help="plot every code instead of each family's kd^2/n frontier",
    )
    ap.add_argument(
        "--weight",
        type=int,
        default=None,
        help="keep only codes whose per-check row weight is within 1 of this",
    )
    ap.add_argument("--min-gain", type=float, default=1.0, metavar="FACTOR",
                    help="thin each family frontier to points improving "
                         "kd^2/n by at least this factor (endpoints always "
                         "kept); 1.0 keeps every point")
    ap.add_argument("--xmax", type=int, default=None,
                    help="drop codes longer than this before building each "
                         "family frontier (filters data, not just the view)")
    ap.add_argument("--mark-weight", action="store_true",
                    help="encode each drawn code's own check weight as marker "
                         "fill (open/half/solid, ascending); use with --weight, "
                         "where the band still spans three values")
    ap.add_argument("--split-templates", nargs="+", default=None, metavar="J,L",
                    help="draw each named (J,L) pair-partition template as its "
                         "own series and drop the rest, e.g. --split-templates "
                         "3,8 4,10")
    ap.add_argument("--title", default=None)
    ap.add_argument("--out", default=None, help="output stem (default: derived)")
    args = ap.parse_args()

    rows = load(args.distance, drop_duplicates=not args.keep_duplicates,
                weight=args.weight, xmax=args.xmax)
    families = FAMILIES
    if args.split_templates:
        keep = [tuple(int(v) for v in t.split(",")) for t in args.split_templates]
        rows, families = split_pair_partition(rows, families, keep)
    thin = not args.all_points
    fig = make_figure(rows, args.variant, args.title, thin,
                      min_gain=args.min_gain, weight=args.weight,
                      families=families,
                      mark_weight=args.mark_weight)

    # An explicit --out is used as given; otherwise the stem is derived from
    # the options.
    if args.out:
        output_stem = pathlib.Path(args.out)
    else:
        stem = f"kd2n_vs_n_{args.variant}"
        if args.distance != "headline":
            stem += f"_{args.distance}"
        if args.weight is not None:
            stem += f"_w{args.weight}"
        if args.all_points:
            stem += "_allpoints"
        if args.xmax is not None:
            stem += f"_n{args.xmax}"
        if args.min_gain > 1.0:
            stem += f"_g{args.min_gain:g}"
        output_stem = REPO_ROOT / "generated" / stem
    output_stem.parent.mkdir(parents=True, exist_ok=True)
    for path in output_paths(output_stem):
        fig.savefig(path)
        print(f"wrote {path}")

    # Codes in drawn families only.
    plotted = [r for r in rows if any(r["family"] in srcs for _, srcs, *_ in families)]
    drawn = 0
    for _, sources, *_ in families:
        pts = [r for r in rows if r["family"] in sources]
        drawn += len(thin_frontier(frontier(pts), args.min_gain)) if thin else len(pts)
    best = max(plotted, key=lambda r: r["fom"])
    print(
        f"{drawn} points drawn from {len(plotted)} codes; best kd^2/n = "
        f"{best['fom']:.1f} at [[{best['n']},{best['k']},{best['d']}]] "
        f"({best['family']})"
    )


if __name__ == "__main__":
    main()
