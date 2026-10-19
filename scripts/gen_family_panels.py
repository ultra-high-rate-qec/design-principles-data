#!/usr/bin/env python
"""The two kd^2/n comparisons as one page-wide, two-panel figure.

Both panels are drawn by ``plot_families.draw_panel`` with the same series
styling, frontier thinning and family colours.  The selections are:

    (a)  every check weight, families combined
    (b)  check weight 8-10, with the (3,8) and (4,10) pair-partition templates
         drawn as separate series

The key is one shared strip under both panels.

Both panels plot kd^2/n computed from ``d_hi``.  For codes whose distance is
not exact this is an upper bound.  The script prints the number of drawn
points in each tier for the caption.

The window n <= 900 filters the data: each family's frontier is rebuilt from
the codes with n <= 900.  It includes ZSZ-LP [[840,168,<=24]] (kd^2/n = 115)
and excludes Mitten [[975,195,<=24]] (115.2).

Usage:  python scripts/gen_family_panels.py [-o generated/noncss_kd2n_panels.pdf]
"""

from __future__ import annotations

import argparse
import collections
import pathlib

import matplotlib

matplotlib.use("Agg")

from matplotlib.lines import Line2D

import paper_style
import plot_families as pf

HERE = pathlib.Path(__file__).resolve().parent
REPO_ROOT = HERE.parent

XMAX = 900
HEADROOM = 1.06
HEIGHT = 2.75


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", "--out", type=pathlib.Path,
                    default=REPO_ROOT / "generated/noncss_kd2n_panels.pdf")
    ap.add_argument("--xmax", type=int, default=XMAX)
    ap.add_argument("--height", type=float, default=HEIGHT)
    a = ap.parse_args(argv)
    a.out.parent.mkdir(parents=True, exist_ok=True)

    paper_style.use_paper_style()
    fig, axes = paper_style.text_figure(a.height, ncols=2)

    specs = [
        dict(ax=axes[0], title="(a) all check weights", weight=None,
             mark_weight=False, split=None),
        dict(ax=axes[1], title="(b) check weight 8--10", weight=9,
             mark_weight=True, split=[(3, 8), (4, 10)]),
    ]

    for spec in specs:
        rows = pf.load("headline", drop_duplicates=True,
                       weight=spec["weight"], xmax=a.xmax)
        families = pf.FAMILIES
        if spec["split"]:
            rows, families = pf.split_pair_partition(rows, families, spec["split"])
        spec["panel"] = pf.draw_panel(
            spec["ax"], rows, "linear", spec["title"], thin=True,
            weight=spec["weight"], mark_weight=spec["mark_weight"],
            families=families, headroom=HEADROOM)

    # Same x window for both panels.
    for spec in specs:
        spec["ax"].set_xlim(0, a.xmax)

    fig.tight_layout(pad=0.35, w_pad=1.6)

    # The check-weight strip goes inside panel (b), the only panel that uses it.
    for spec in specs:
        if not spec["mark_weight"]:
            continue
        row = pf.check_weight_row(spec["panel"]["weights"], spec["panel"]["fill_of"])
        strip, hidden = pf._place(fig, spec["ax"], [row],
                                  ["upper left", "upper center", "lower right"])
        if strip is None:
            raise SystemExit(
                f"panel {spec['title']!r}: the check-weight strip covers "
                f"{hidden} point(s) in every corner tried")

    # Panel (a)'s handles key both panels; every family in (b) is also in (a).
    handles = list(specs[0]["panel"]["handles"])
    handles.append(Line2D([0], [0], lw=0, marker="none", color=pf.MUTED,
                          label=r"$^{*}$this work"))
    key = paper_style.below_legend(
        fig, handles, [h.get_label() for h in handles], ncol=4, y=0.0,
        handletextpad=0.4, columnspacing=1.4, labelspacing=0.28, handlelength=1.5)

    # Grow the canvas height by the key's height; the width stays fixed.
    fig.canvas.draw()
    inches = key.get_window_extent().height / fig.dpi
    fig.set_size_inches(paper_style.TEXT_WIDTH, a.height + inches + 0.08)
    fig.canvas.draw()
    height = key.get_window_extent().transformed(fig.transFigure.inverted()).height
    fig.tight_layout(pad=0.35, w_pad=1.6, rect=(0, height + 0.02, 1, 1))

    paper_style.save(fig, a.out)
    paper_style.save(fig, a.out.with_suffix(".png"), dpi=300)
    print(f"wrote {a.out.name}: n <= {a.xmax}, "
          f"panel tops {', '.join('%.0f' % s['ax'].get_ylim()[1] for s in specs)}")
    # Tier counts of the drawn points, for the caption.
    for spec in specs:
        drawn = spec["panel"]["drawn_rows"]
        tiers = collections.Counter(r["d_bound"] for r in drawn)
        bounded = len(drawn) - tiers["exact"]
        print(f"  {spec['title']}: {len(drawn)} points drawn, {bounded} of them "
              f"upper bounds rather than exact distances ({dict(tiers)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
