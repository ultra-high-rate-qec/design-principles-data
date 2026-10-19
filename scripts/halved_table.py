#!/usr/bin/env python
"""The halved non-CSS frontier, read from this repository's own code table.

Figures 3 and 4 read the ``Halved non-CSS (this work)`` rows of
``code_families.csv``, the table the manuscript's catalogue tables are built
from.  Cells listed in ``COMPARISON_ONLY_EXCLUSIONS`` are read from the
reversing-fold catalogues in ``codes/reverse_fold`` instead.

Both figures use the same cell set, tiers and frontier rule.  Fig. 4 also
applies :func:`withhold_unproved`; Fig. 3 draws those cells as a dashed tail.

A *cell* is a (family, n) pair, and its value is the maximum over the
realizations at that blocklength.  For example, (3,10) at n=500 has five
realizations with d in {8, 11, 13, 14, 14}.

Evidence tiers come from the table's ``note`` field:

    exact                 a completed exhaustion met the witness; d is proved
    bracketed             partial exhaustion; proved floor, unproved ceiling
    witness upper bound   a floor from elsewhere, ceiling from the witness
    unmeasured            a witness only; no floor

Values in the last three tiers are upper bounds and are drawn hollow.
"""

from __future__ import annotations

import collections
import csv
import json
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
REPO_ROOT = HERE.parent
FAMILIES = REPO_ROOT / "data/comparison/code_families.csv"
SPECS = REPO_ROOT / "codes/reverse_fold/catalogue.json"

# Cells absent from code_families.csv (excluded from the cross-family
# comparison, Figs. 6 and 7) that Figs. 3 and 4 read from the reversing-fold
# catalogues.
COMPARISON_ONLY_EXCLUSIONS = {("j4l16", 448)}

FAMILY_LABEL = "Halved non-CSS (this work)"
NAME_RE = re.compile(r"fold_j(\d+)l(\d+)_P(\d+)")

# The tier vocabulary of the note field, and whether the value is proved.
TIERS = {
    "exact": True,
    "bracketed": False,
    "witness upper bound": False,
    "unmeasured": False,
}

# The spec catalogue's distance status, in the note field's tier vocabulary.
SPEC_TIERS = {"exact": "exact", "bracketed": "bracketed", "upper_bound_only": "unmeasured"}

# (3,8) n=500 is P=125 = 5^3 (n = 4P for L=8).  Its lift measured 13 from 957
# instances; neighbours P=116 and P=120 reached 18.  code_families.csv does not
# currently carry the cell.
EXCLUDE_CELLS = {("j3l8", 500)}

# Rows kept in code_families.csv but drawn by no figure: the plain (4,12) P61
# and P83 folds, with proved floors 16 and 17 and witness ceilings of 24.
# plot_families.load() skips the same rows.
UNPLOTTED = {"fold_j4l12_P61", "fold_j4l12_P83"}


def _tier(row: dict) -> str:
    """The evidence tier, from the second clause of the note field."""
    parts = [p.strip() for p in row["note"].split(";")]
    if len(parts) < 2 or parts[1] not in TIERS:
        raise ValueError(f"unrecognised evidence tier in note: {row['note']!r}")
    return parts[1]


def _rows(path: pathlib.Path) -> list[dict]:
    with path.open(newline="") as fh:
        rows = [r for r in csv.DictReader(fh)
                if r["family"] == FAMILY_LABEL and r["name"] not in UNPLOTTED]
    if not rows:
        raise ValueError(f"no {FAMILY_LABEL!r} rows in {path}")

    out = []
    for r in rows:
        m = NAME_RE.match(r["name"])
        if not m:
            raise ValueError(f"cannot read (J, L, P) from name {r['name']!r}")
        J, L, P = (int(g) for g in m.groups())
        st = _tier(r)
        lb = int(r["d_lo"]) if r["d_lo"] else None
        ub = int(r["d_hi"])

        # The tier, the d_bound column and the bracket must agree.
        exact = TIERS[st]
        if exact != (r["d_bound"] == "exact"):
            raise ValueError(f"{r['name']}: tier {st!r} against d_bound {r['d_bound']!r}")
        if exact and lb != ub:
            raise ValueError(f"{r['name']}: exact but bracketed {lb}..{ub}")
        if not exact and lb is not None and lb >= ub:
            raise ValueError(f"{r['name']}: bound {lb}..{ub} is not a bracket")
        if (st == "unmeasured") != (lb is None):
            raise ValueError(f"{r['name']}: tier {st!r} with lower bound {lb!r}")

        out.append({"family": f"j{J}l{L}", "J": J, "L": L, "P": P,
                    "n": int(r["n"]), "k": int(r["k"]),
                    "ub": ub, "lb": lb, "st": st, "exact": exact,
                    "name": r["name"]})
    return out


def spec_entries() -> list[dict]:
    """Every reversing-fold catalogue entry, read through the family index SPECS."""
    index = json.loads(SPECS.read_text())
    return [e for f in index["families"]
            for e in json.loads((SPECS.parent / f["catalogue"]["path"]).read_text())["codes"]]


def _readmitted() -> list[dict]:
    """The comparison-only exclusions, read from the reversing-fold catalogues."""
    if not SPECS.exists():
        raise FileNotFoundError(f"the reversing-fold index {SPECS.name} is a required input and is missing: {SPECS}")
    out = []
    for e in spec_entries():
        if (e["family"], e["n"]) not in COMPARISON_ONLY_EXCLUSIONS:
            continue
        d = e["distance"]
        out.append({"family": e["family"], "J": e["J"], "L": e["L"], "P": e["P"],
                    "n": e["n"], "k": e["k"], "ub": d["upper_bound"], "lb": d["lower_bound"],
                    "st": SPEC_TIERS[d["status"]], "exact": d["status"] == "exact",
                    "name": "fold_j%dl%d_P%d" % (e["J"], e["L"], e["P"])})
    return out


def cells(path: pathlib.Path | None = None) -> list[dict]:
    """One representative realization per (family, n), best code first.

    The representative is the realization with the largest upper bound.  On
    the current table it also has the largest lower bound in its cell; a test
    checks this.
    """
    path = path or FAMILIES
    rows = _rows(path)
    # Readmitted cells are added only when reading FAMILIES, not a test fixture.
    if path == FAMILIES:
        rows = rows + _readmitted()

    by_cell: dict[tuple[str, int], list[dict]] = collections.defaultdict(list)
    for r in rows:
        by_cell[(r["family"], r["n"])].append(r)

    out = []
    for key, group in by_cell.items():
        if key in EXCLUDE_CELLS:
            continue
        # Keep only the modal k in a cell; e.g. (3,10) n=500 has k=202 and one
        # k=203 realization, which is dropped.
        counts = collections.Counter(r["k"] for r in group)
        top = max(counts.values())
        modal = max((k for k, c in counts.items() if c == top),
                    key=lambda k: max(r["ub"] for r in group if r["k"] == k))
        group = [r for r in group if r["k"] == modal]
        out.append(max(group, key=lambda r: (r["ub"], r["lb"] or 0, r["exact"])))

    return sorted(out, key=lambda r: (r["J"], r["L"], r["n"]))


def by_family(path: pathlib.Path | None = None) -> dict[tuple[int, int], list[dict]]:
    """:func:`cells`, grouped by (J, L) and sorted by n within each family."""
    out: dict[tuple[int, int], list[dict]] = {}
    for r in cells(path):
        out.setdefault((r["J"], r["L"]), []).append(r)
    return out


def staircase(rows: list[dict]) -> list[dict]:
    """The Pareto frontier of one family: cells no shorter cell matches on d.

    A cell is kept when its ``ub`` exceeds that of every shorter kept cell.
    The manuscript's catalogue tables select rows by the same rule.  Ties go
    to the shorter blocklength, and among equals at one length to the larger
    bound.
    """
    out: list[dict] = []
    best = 0
    for r in sorted(rows, key=lambda r: (r["n"], -r["ub"])):
        if r["ub"] > best:
            out.append(r)
            best = r["ub"]
    return out


def certified_staircase(rows: list[dict]) -> list[dict]:
    """The Pareto frontier of one family on the proved floor ``lb``.

    Same rule as :func:`staircase` with ``lb`` in place of ``ub``.  The two
    sets can differ: in (4,10), [[260,55]] (lb 18, ub 20) is on this frontier
    and not on :func:`staircase`, because n=200 has ub 20 and lb 16.  Cells
    with no floor are excluded; ties go to the shorter blocklength.
    """
    out: list[dict] = []
    best = 0
    for r in sorted(rows, key=lambda r: (r["n"], -(r["lb"] or 0))):
        if r["lb"] is not None and r["lb"] > best:
            out.append(r)
            best = r["lb"]
    return out


def withhold_unproved(f: list[dict]) -> list[dict]:
    """Drop ``unmeasured`` cells past a proved one.

    An ``unmeasured`` cell is dropped when the family has an ``exact`` cell at
    a shorter ``n``.  ``bracketed`` cells are kept.  A family with no
    ``exact`` cell, such as (4, 16), keeps every cell.

    Fig. 4 applies this and Fig. 3 does not, so (4, 10) ends at 23 in Fig. 3
    and at 20 in Fig. 4.  On the current data it removes six cells: five in
    (4, 10) and one in (4, 12).
    """
    exact_n = [r["n"] for r in f if r["st"] == "exact"]
    if not exact_n:
        return f
    return [r for r in f if not (r["st"] == "unmeasured" and r["n"] > min(exact_n))]
