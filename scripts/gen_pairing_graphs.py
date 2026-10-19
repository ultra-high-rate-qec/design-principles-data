#!/usr/bin/env python
"""Emit the TikZ for the CPM-PP pairing graphs of Sec.~III.

The pairing graphs depend only on the pair-partition array M.  The script
reads the array and derives the six graphs, their edge colours, and the girth
printed in each panel title.

Gamma^X_j is read down column j (fixed j, colour i runs over the X-block rows);
Gamma^Z_i is read across row i (fixed i, colour j runs over the Z-block rows).
``verify()`` checks that the transposed array yields the swapped family.

Each panel title reports the girth g(Gamma), the length of the shortest cycle.
A cycle of length r in a pairing graph forces a Tanner cycle of length at most
2r.  Girth is computed on the multigraph: two parallel edges are a cycle of
length two, which is a violation of Eq. (no-pair-reuse).

Data: ``pp_array_j3_l8.json``, which holds the array and the girths published
for it.  The array is from the CPM-PP study of Okada and Kasai
(arXiv:2607.14091), whose Fig. 3 draws the same six graphs.  ``verify()``
compares the computed girths with the file's ``reference_girths``.

Usage:  python scripts/gen_pairing_graphs.py [-o generated/pairing_graphs.tex]
"""

from __future__ import annotations

import argparse
import itertools
import json
import pathlib
import re
from collections import deque

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = REPO_ROOT / "data/construction/pp_array_j3_l8.json"

# Colour styles, in colour order, one per colour class (J = 3).
TRIANGLE_FILL = "orange!88!red"
TRIANGLE_OPACITY = 0.12

STYLES = [
    ("pairzero", "draw=blue!70!black,line width=0.8pt"),
    ("pairone", "draw=red!75!black,line width=0.8pt,dashed"),
    ("pairtwo", "draw=green!45!black,line width=0.9pt,dotted"),
]


def parse(entry: str) -> list[tuple[int, int]]:
    """Parse '03,12,46,57' into sorted unordered pairs."""
    pairs = [tuple(sorted((int(t[0]), int(t[1])))) for t in entry.split(",")]
    return sorted(pairs)


def perfect_matching_size(pairs: list[tuple[int, int]]) -> int:
    """Number of vertices covered, asserting the pairs partition Z_L."""
    seen = [v for p in pairs for v in p]
    assert len(seen) == len(set(seen)), f"not disjoint: {pairs}"
    assert set(seen) == set(range(len(seen))), f"not a partition of Z_L: {pairs}"
    return len(seen)


def girth(edges: list[tuple[int, int]], n: int) -> int | float:
    """Shortest cycle of the multigraph on n vertices.

    Parallel edges are a cycle of length two and are tested first.
    """
    if len(set(edges)) < len(edges):
        return 2
    adj: list[list[int]] = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    best = float("inf")
    for root in range(n):
        dist = {root: 0}
        parent = {root: -1}
        q = deque([root])
        while q:
            x = q.popleft()
            for y in adj[x]:
                if y not in dist:
                    dist[y] = dist[x] + 1
                    parent[y] = x
                    q.append(y)
                elif y != parent[x]:
                    best = min(best, dist[x] + dist[y] + 1)
    return best


def triangles(graph: list[list[tuple[int, int]]], n: int) -> list[tuple[int, ...]]:
    """Vertex triples spanning a 3-cycle, over all colour classes at once.

    A triangle forces a Tanner 6-cycle in every lift of the array.  The figure
    shades them.
    """
    edges = {tuple(sorted(e)) for e in flat(graph)}
    adj: dict[int, set[int]] = {v: set() for v in range(n)}
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    return [
        t
        for t in itertools.combinations(range(n), 3)
        if all(b in adj[a] for a, b in itertools.combinations(t, 2))
    ]


def pairing_graphs(array: list[list[str]]) -> tuple[list, list, int]:
    """Return (Gamma^X by j, Gamma^Z by i, L).

    Each graph is a list of colour classes, colour c being a list of pairs.
    Gamma^X_j reads DOWN column j; Gamma^Z_i reads ACROSS row i.
    """
    m = [[parse(e) for e in row] for row in array]
    j_count = len(m)
    assert all(len(row) == j_count for row in m), "array must be square"
    sizes = {perfect_matching_size(cell) for row in m for cell in row}
    assert len(sizes) == 1, f"entries disagree on L: {sizes}"
    ell = sizes.pop()
    gamma_x = [[m[i][j] for i in range(j_count)] for j in range(j_count)]
    gamma_z = [[m[i][j] for j in range(j_count)] for i in range(j_count)]
    return gamma_x, gamma_z, ell


def flat(graph: list[list[tuple[int, int]]]) -> list[tuple[int, int]]:
    return [e for cls in graph for e in cls]


def load(path: pathlib.Path) -> tuple[list[list[str]], dict]:
    """Return (array, reference girths), checking J and L in the file against
    the array."""
    rec = json.loads(path.read_text())
    array = rec["array"]
    assert len(array) == rec["J"], f"J={rec['J']} but array has {len(array)} rows"
    _, _, ell = pairing_graphs(array)
    assert ell == rec["L"], f"L={rec['L']} but entries partition Z_{ell}"
    return array, rec["reference_girths"]


def cross_check_manuscript(array: list[list[str]]) -> str:
    """Assert the data file matches the array typeset in ``cpm_pp.tex``.

    The manuscript's ``aligned`` block is parsed and compared with the JSON
    array.  The check is skipped when the section file is absent, as in this
    repository.
    """
    tex = REPO_ROOT / "sections" / "cpm_pp.tex"
    if not tex.exists():
        return "manuscript not present, cross-check skipped"
    block = re.search(
        r"\\begin\{aligned\}(.*?)\\end\{aligned\}", tex.read_text(), re.S
    )
    assert block, "could not locate the example array in cpm_pp.tex"
    cells = dict(
        re.findall(r"M_\{(\d\d)\}&=\\langle([0-9,]+)\\rangle", block.group(1))
    )
    j = len(array)
    typeset = [[cells.get(f"{i}{k}") for k in range(j)] for i in range(j)]
    assert typeset == array, (
        f"data file and manuscript disagree:\n  tex  {typeset}\n  json {array}"
    )
    return "matches the array typeset in cpm_pp.tex"


def verify(array: list[list[str]], reference: dict) -> None:
    """Structural checks on the array and its pairing graphs."""
    gx, gz, ell = pairing_graphs(array)
    j = len(array)

    # 1. The X and Z families are swapped by transposing the array.
    tx, tz, _ = pairing_graphs([list(col) for col in zip(*array, strict=True)])
    assert tx == gz and tz == gx, "Gamma^X / Gamma^Z read in the wrong direction"

    # 2. Every graph is J-regular on Z_L: each colour class is a perfect
    #    matching, so every vertex sees exactly one edge per colour.
    for graph in gx + gz:
        deg = [0] * ell
        for u, v in flat(graph):
            deg[u] += 1
            deg[v] += 1
        assert deg == [j] * ell, f"not {j}-regular: {deg}"

    # 3. The no-pair-reuse condition of Eq. (cpmpp-no-pair-reuse), stated on
    #    the array: no row or column uses a pair twice.
    m = [[set(parse(e)) for e in row] for row in array]
    for i in range(j):
        for a, b in itertools.combinations(range(j), 2):
            assert not (m[i][a] & m[i][b]), f"row {i} reuses a pair"
            assert not (m[a][i] & m[b][i]), f"column {i} reuses a pair"

    # 4. Girths match the reference values from Fig. 3 of arXiv:2607.14091.
    published = {k: reference[k] for k in ("X", "Z")}
    got = {
        "X": [girth(flat(g), ell) for g in gx],
        "Z": [girth(flat(g), ell) for g in gz],
    }
    assert got == published, f"girths disagree with the reference: {got}"


def emit(array: list[list[str]]) -> str:
    gx, gz, ell = pairing_graphs(array)
    j = len(array)
    assert j <= len(STYLES), f"need {j} colour styles, have {len(STYLES)}"

    # v0 at the top, then clockwise, as in the reference layout.
    angles = ", ".join(f"{v}/{(90 - v * 360 // ell) % 360}" for v in range(ell))

    out = [
        "% AUTO-GENERATED by gen_pairing_graphs.py -- do not edit by hand.",
        "% Pairing graphs derived from the pair-partition array printed in",
        "% Sec. III; edge lists and girths are computed, not transcribed.",
        "% Layout follows Fig. 3 of arXiv:2607.14091, which draws the same array.",
        "\\begingroup",
        "\\tikzset{",
    ]
    for name, spec in STYLES[:j]:
        out.append(f"  {name}/.style={{{spec}}},")
    out += [
        f"  tricell/.style={{fill={TRIANGLE_FILL},"
        f"fill opacity={TRIANGLE_OPACITY},draw=none}},",
        "  pairvertex/.style={circle,draw=black,fill=white,inner sep=0pt,",
        "    minimum size=3.2mm,font=\\scriptsize}",
        "}",
        "\\newcommand{\\paircoords}{%",
        f"  \\foreach \\v/\\a in {{{angles}}}",
        "    \\coordinate (v\\v) at (\\a:0.90cm);%",
        "}",
        "\\newcommand{\\pairnodes}{%",
        f"  \\foreach \\v in {{0,...,{ell - 1}}} \\node[pairvertex] at (v\\v) {{\\v}};%",
        "}",
        "\\newcommand{\\pairtitle}[2]{\\multicolumn{1}{c}{$#1\\;(g=#2)$}}",
        "\\setlength{\\tabcolsep}{3pt}",
        "\\begin{tabular}{" + "c" * j + "}",
    ]

    def panel(graph: list[list[tuple[int, int]]]) -> list[str]:
        lines = ["\\begin{tikzpicture}", "  \\paircoords"]
        tris = triangles(graph, ell)
        # A graph has a triangle exactly when its girth is three.
        assert bool(tris) == (girth(flat(graph), ell) == 3), "triangle/girth disagree"
        for tri in tris:
            span = "--".join(f"(v{v})" for v in tri)
            lines.append(f"  \\fill[tricell] {span}--cycle;")
        for (name, _), cls in zip(STYLES, graph, strict=False):
            edges = " ".join(f"(v{u})--(v{v})" for u, v in cls)
            lines.append(f"  \\draw[{name}] {edges};")
        lines += ["  \\pairnodes", "\\end{tikzpicture}"]
        return lines

    for sup, family in (("X", gx), ("Z", gz)):
        titles = [
            f"\\pairtitle{{\\Gamma_{idx}^{sup}}}{{{girth(flat(g), ell)}}}"
            for idx, g in enumerate(family)
        ]
        out.append(" & ".join(titles) + " \\\\[1mm]")
        for idx, g in enumerate(family):
            out += panel(g)
            out.append("&" if idx < j - 1 else ("\\\\[1mm]" if sup == "X" else ""))

    out.append("\\end{tabular}")

    # Colour legend, one entry per X-block row index.
    out += ["", "\\vspace{1mm}", "\\begin{tikzpicture}[baseline=-0.6ex]"]
    for c, (name, _) in enumerate(STYLES[:j]):
        x = c * 1.18
        out.append(f"  \\draw[{name}] ({x:.2f},0)--({x + 0.65:.2f},0);")
        out.append(
            f"  \\node[anchor=west,font=\\scriptsize] at ({x + 0.72:.2f},0) {{{c}}};"
        )
    x = j * 1.18
    out.append(f"  \\fill[tricell] ({x:.2f},-0.10) rectangle ({x + 0.55:.2f},0.16);")
    out.append(
        f"  \\node[anchor=west,font=\\scriptsize] at ({x + 0.62:.2f},0) {{triangle}};"
    )
    out += ["\\end{tikzpicture}", "\\endgroup", ""]
    return "\n".join(out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=pathlib.Path, default=DATA)
    ap.add_argument(
        "-o", "--out", type=pathlib.Path,
        default=REPO_ROOT / "generated/pairing_graphs.tex",
    )
    a = ap.parse_args(argv)

    a.out.parent.mkdir(parents=True, exist_ok=True)
    array, reference = load(a.data)
    verify(array, reference)
    note = cross_check_manuscript(array)
    a.out.write_text(emit(array))

    gx, gz, ell = pairing_graphs(array)
    print(f"wrote {a.out}")
    print(f"  J={len(array)}  L={ell}")
    print(f"  {note}")
    for sup, family in (("X", gx), ("Z", gz)):
        for idx, g in enumerate(family):
            print(f"  Gamma^{sup}_{idx}: {len(flat(g))} edges, g={girth(flat(g), ell)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
