#!/usr/bin/env python3
"""Reconstruct the n=372 binomial pair-partition instances and validate their algebra.

Self-contained: numpy only, no research evidence, no project imports. It rebuilds
each code from its compact term-exponent definition and checks the properties that
make it the code it claims to be.

What this DOES check
    N and K, row/column weights, CSS orthogonality Hx @ Hz.T == 0 (mod 2),
    girth 6 (no 4-cycle in either Tanner graph), and whether the all-ones vector
    lies in each stabiliser row space. For the distance it checks the upper bound:
    the stored X logical lies in ker(Hz) outside rowspace(Hx), the stored Z logical
    lies in ker(Hx) outside rowspace(Hz), and both have the recorded weight. It also
    checks that the stored X<->Z swap maps rowspace(Hx) onto rowspace(Hz) and back,
    so the X and Z distances are equal.

What this does NOT check
    The lower bound. It comes from an exhaustive search for X logicals whose
    evidence is outside this repository; the instance records its hash.

Construction
    A pair-partition CSS code over a finite abelian group G with |G| = prod(moduli).
    Each protograph cell holds a list of group elements (terms); the cell lifts to
    the sum of the regular-representation permutation matrices of its terms. Hx is
    built from e_terms, Hz from d_terms. Orthogonality is what the pair partition
    buys, and it is checked here rather than assumed.

The all-ones check is not decoration: summing all |G| rows of one block-row gives
every column a count equal to the terms per cell, mod 2. An odd count puts the
all-ones vector in the row space, which forces every logical to even weight and so
makes the distance even. That is a one-way implication. A monomial code (1
term/cell) always has the property; an even count does not rule it out, and
ppbinom_n372_k128_b has 2 terms per cell and carries it anyway, reached by a
row combination the parity argument says nothing about. So the flag is measured
per instance below rather than inferred from terms_per_cell.

Usage:  python3 validate_instances.py [instances_dir]
Exit status is non-zero if any instance fails a check.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np


def group_order(moduli: list[int]) -> int:
    n = 1
    for m in moduli:
        n *= int(m)
    return n


def element_index(elem: list[int], moduli: list[int]) -> int:
    """Mixed-radix index of a group element, last factor fastest."""
    idx = 0
    for value, modulus in zip(elem, moduli, strict=True):
        idx = idx * int(modulus) + (int(value) % int(modulus))
    return idx


def translation_matrix(elem: list[int], moduli: list[int]) -> np.ndarray:
    """Regular representation of `elem`: the permutation h -> h - elem on G.

    The sign is not cosmetic. Both signs give a valid CSS code with identical
    n, k, degree profile, girth and distance -- they differ by a permutation --
    so every structural check passes either way. Only a matrix-level comparison
    against the generating library distinguishes them, and h - elem is the one
    that reproduces the published instances byte for byte.
    """
    order = group_order(moduli)
    mat = np.zeros((order, order), dtype=np.uint8)
    # enumerate every h in G in the same mixed-radix order
    for row in range(order):
        rem = row
        coords = []
        for modulus in reversed(moduli):
            coords.append(rem % int(modulus))
            rem //= int(modulus)
        coords.reverse()
        shifted = [
            (c - int(v)) % int(m) for c, v, m in zip(coords, elem, moduli, strict=True)
        ]
        mat[row, element_index(shifted, moduli)] = 1
    return mat


def as_element(term, moduli: list[int]) -> list[int]:
    """Normalise a serialised term to a coordinate list.

    A cyclic group is written with a bare int exponent (``5``); a product group
    needs one coordinate per factor (``[1, 19]``). Both spellings appear in the
    instances here, so accept each rather than assuming one.
    """
    if isinstance(term, (list, tuple)):
        return [int(v) for v in term]
    if len(moduli) != 1:
        raise ValueError(f"bare int term {term!r} needs a cyclic group, got moduli {moduli}")
    return [int(term)]


def lift(terms: list, moduli: list[int]) -> np.ndarray:
    """Lift a protograph of term-lists into a binary matrix over GF(2)."""
    order = group_order(moduli)
    rows = len(terms)
    cols = len(terms[0])
    out = np.zeros((rows * order, cols * order), dtype=np.uint8)
    for i, row in enumerate(terms):
        for j, cell in enumerate(row):
            block = np.zeros((order, order), dtype=np.uint8)
            for term in cell:
                block ^= translation_matrix(as_element(term, moduli), moduli)
            out[i * order : (i + 1) * order, j * order : (j + 1) * order] = block
    return out


def gf2_rank(mat: np.ndarray) -> int:
    m = mat.copy().astype(np.uint8) % 2
    rows, cols = m.shape
    rank = 0
    for col in range(cols):
        pivot = None
        for r in range(rank, rows):
            if m[r, col]:
                pivot = r
                break
        if pivot is None:
            continue
        m[[rank, pivot]] = m[[pivot, rank]]
        hit = np.nonzero(m[:, col])[0]
        hit = hit[hit != rank]
        if hit.size:
            m[hit] ^= m[rank]
        rank += 1
        if rank == rows:
            break
    return rank


def element_coords(index: int, moduli: list[int]) -> list[int]:
    """Inverse of element_index."""
    coords = []
    for modulus in reversed(moduli):
        coords.append(index % int(modulus))
        index //= int(modulus)
    return coords[::-1]


def is_logical(support: list[int], checks: np.ndarray, stabilisers: np.ndarray, weight: int) -> bool:
    """True if the support has the given weight, lies in ker(checks) and is outside rowspace(stabilisers)."""
    if len(set(support)) != len(support) or len(support) != weight:
        return False
    v = np.zeros(checks.shape[1], dtype=np.uint8)
    v[support] = 1
    in_kernel = not ((checks.astype(np.int64) @ v) % 2).any()
    return in_kernel and gf2_rank(np.vstack([stabilisers, v])) > gf2_rank(stabilisers)


def swap_exchanges(hx: np.ndarray, hz: np.ndarray, swap: dict, moduli: list[int]) -> bool:
    """True if column (g, j) -> (offsets[j] - g, sigma[j]) maps rowspace(hx) onto rowspace(hz) and back."""
    order = group_order(moduli)
    sigma = swap["sigma"]
    blocks = hx.shape[1] // order
    if sorted(sigma) != list(range(blocks)):
        return False
    image = np.empty(hx.shape[1], dtype=np.int64)
    for j in range(blocks):
        offset = as_element(swap["offsets"][j], moduli)
        for i in range(order):
            g = element_coords(i, moduli)
            image[j * order + i] = sigma[j] * order + element_index([o - x for o, x in zip(offset, g)], moduli)

    def moved(mat):
        out = np.zeros_like(mat)
        out[:, image] = mat
        return out

    def same_rowspace(a, b):
        return gf2_rank(a) == gf2_rank(b) == gf2_rank(np.vstack([a, b]))

    return same_rowspace(moved(hx), hz) and same_rowspace(moved(hz), hx)


def has_four_cycle(mat: np.ndarray) -> bool:
    """A 4-cycle exists iff two columns share two or more rows."""
    m = mat.astype(np.int64) % 2
    overlap = m.T @ m
    np.fill_diagonal(overlap, 0)
    return bool((overlap >= 2).any())


def tanner_girth(mat: np.ndarray) -> int | None:
    """Length of the shortest cycle in the bipartite graph of the check rows."""
    rows, cols = mat.shape
    adj = [[] for _ in range(rows + cols)]
    for r, c in zip(*np.nonzero(mat % 2)):
        adj[int(r)].append(rows + int(c))
        adj[rows + int(c)].append(int(r))
    best = None
    for start in range(rows):
        dist, parent, queue = {start: 0}, {start: -1}, [start]
        for u in queue:
            for w in adj[u]:
                if w not in dist:
                    dist[w], parent[w] = dist[u] + 1, u
                    queue.append(w)
                elif parent[u] != w:
                    length = dist[u] + dist[w] + 1
                    best = length if best is None else min(best, length)
    return best


def d_follows_sigma(rec: dict, moduli: list[int]) -> bool:
    """True if d_terms[i][l] = -e_terms[i][sigma[l]] as multisets of group elements."""
    sigma = rec["sigma"]

    def norm(cell, sign):
        return sorted(tuple((sign * v) % int(m) for v, m in zip(as_element(term, moduli), moduli)) for term in cell)

    return all(norm(rec["d_terms"][i][l], 1) == norm(rec["e_terms"][i][sigma[l]], -1)
               for i in range(len(rec["e_terms"])) for l in range(len(sigma)))


def ones_in_rowspace(mat: np.ndarray) -> bool:
    base = gf2_rank(mat)
    stacked = np.vstack([mat, np.ones((1, mat.shape[1]), dtype=np.uint8)]) % 2
    return gf2_rank(stacked) == base


def validate(path: Path) -> bool:
    rec = json.loads(path.read_text())
    moduli = [int(m) for m in rec["group"]]
    hx = lift(rec["e_terms"], moduli)
    hz = lift(rec["d_terms"], moduli)

    n = hx.shape[1]
    k = n - gf2_rank(hx) - gf2_rank(hz)
    terms_per_cell = sorted({len(c) for row in rec["e_terms"] for c in row})
    row_wt_x = sorted({int(v) for v in hx.sum(1)})
    col_wt_x = sorted({int(v) for v in hx.sum(0)})
    row_wt_z = sorted({int(v) for v in hz.sum(1)})
    col_wt_z = sorted({int(v) for v in hz.sum(0)})
    orthogonal = bool((((hx.astype(np.int64) @ hz.T.astype(np.int64)) % 2) == 0).all())
    girth6 = not has_four_cycle(hx) and not has_four_cycle(hz)
    parity_x = ones_in_rowspace(hx)
    parity_z = ones_in_rowspace(hz)
    distance = rec["distance"]
    x_logical = is_logical(distance["x_logical_support"], hz, hx, distance["value"])
    z_logical = is_logical(distance["z_logical_support"], hx, hz, distance["value"])
    swap = swap_exchanges(hx, hz, distance["xz_swap"], moduli)
    girth = (tanner_girth(hx), tanner_girth(hz))
    bound = distance["lower_bound"]
    # An all-ones row in rowspace(Hz) makes every X logical even, so a search through d-2 suffices.
    lower = (not bound["all_x_logicals_even"] or parity_z) and (
        bound["excluded_through_weight"] == distance["value"] - 1
        or (bound["excluded_through_weight"] == distance["value"] - 2 and bound["all_x_logicals_even"]))

    checks = {
        "n matches": n == rec["n"],
        "k matches": k == rec["k"],
        "row weight x": row_wt_x == [rec["row_weight"]],
        "col weight x": col_wt_x == [rec["column_weight"]],
        "row weight z": row_wt_z == [rec["row_weight"]],
        "col weight z": col_wt_z == [rec["column_weight"]],
        "CSS orthogonal": orthogonal,
        "girth 6": girth6,
        "girth matches": girth == (rec["girth"], rec["girth"]),
        "terms per cell": terms_per_cell == [rec["terms_per_cell"]],
        "D = -E o sigma": d_follows_sigma(rec, moduli),
        "lower bound reaches d": lower,
        "all-ones in rowspace(Hx)": parity_x == rec["all_ones_in_rowspace_hx"],
        "all-ones in rowspace(Hz)": parity_z == rec["all_ones_in_rowspace_hz"],
        "X logical witness": x_logical,
        "Z logical witness": z_logical,
        "X<->Z swap": swap,
    }
    ok = all(checks.values())
    print(f"{path.name}")
    print(
        f"   [[{n},{k}]]  terms/cell={terms_per_cell}  group={moduli}  "
        f"row_wt={row_wt_x}  col_wt={col_wt_x}"
    )
    print(
        f"   orthogonal={orthogonal}  girth6={girth6}  "
        f"all_ones_in_rowspace=(Hx:{parity_x}, Hz:{parity_z})"
    )
    print(
        f"   weight-{distance['value']} witnesses: X={x_logical}  Z={z_logical}  X<->Z swap={swap}"
        f"  (lower bound not replayed here)"
    )
    for name, passed in checks.items():
        if not passed:
            print(f"   FAIL: {name}")
    print(f"   => {'OK' if ok else 'FAILED'}")
    return ok


def main() -> int:
    base = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "instances"
    paths = sorted(base.glob("*.json"))
    if not paths:
        print(f"no instances found under {base}", file=sys.stderr)
        return 2
    results = [validate(p) for p in paths]
    print(f"\n{sum(results)}/{len(results)} instances validated")
    return 0 if all(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
