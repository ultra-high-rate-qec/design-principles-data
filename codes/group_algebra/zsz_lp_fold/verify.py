#!/usr/bin/env python3
"""Rebuild the two halved ZSZ-LP instances of the paper's appendix table and check it.

Uses only the Python standard library. For each instance this checks the group, phi,
the derived seeds, the admissible twists, the parent code, the involution, the fold
and its structure counts, and one explicit parent logical and fold logical. Every
distance in the table is an upper bound; no lower bound is claimed or checked.
"""
from __future__ import annotations

import json
import sys
from collections import deque
from pathlib import Path

DEFAULT = Path(__file__).resolve().parent / 'instances.json'
BLOCK_IMAGE = [0, 2, 1, 3, 4]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def popcount(word):
    return bin(word).count('1')


def support(word):
    return [i for i in range(word.bit_length()) if word >> i & 1]


def word(indices):
    out = 0
    for i in indices:
        out |= 1 << i
    return out


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            lead = row.bit_length() - 1
            if lead not in pivots:
                pivots[lead] = row
                break
            row ^= pivots[lead]
    return len(pivots)


def in_span(rows, vector):
    return rank(list(rows) + [vector]) == rank(rows)


class Group:
    """Z_l1 semidirect_q Z_l2; element x^i y^j has index i + l1*j."""

    def __init__(self, l1, l2, q):
        require(l1 > 0 and l2 > 0 and pow(q, l2, l1) == 1 % l1, 'q^l2 must be 1 mod l1')
        self.l1, self.l2, self.q = l1, l2, q
        self.size = l1 * l2

    def index(self, pair):
        i, j = pair
        return i % self.l1 + self.l1 * (j % self.l2)

    def pair(self, g):
        return g % self.l1, g // self.l1

    def mul(self, g, h):
        (i, j), (u, v) = self.pair(g), self.pair(h)
        return self.index(((i + pow(self.q, j, self.l1) * u), j + v))

    def inv(self, g):
        i, j = self.pair(g)
        return self.index((-i * pow(self.q, (self.l2 - j) % self.l2, self.l1), -j))

    def power(self, g, e):
        out = 0
        for _ in range(e):
            out = self.mul(out, g)
        return out


def automorphism(G, image_x, image_y):
    """The map x^i y^j -> phi(x)^i phi(y)^j, checked to be an involutive automorphism."""
    require(G.power(image_x, G.l1) == 0 and G.power(image_y, G.l2) == 0 and
            G.mul(G.mul(image_y, image_x), G.inv(image_y)) == G.power(image_x, G.q),
            'phi does not respect the presentation')
    images = [G.mul(G.power(image_x, i), G.power(image_y, j))
              for g in range(G.size) for i, j in [G.pair(g)]]
    require(sorted(images) == list(range(G.size)), 'phi is not a bijection')
    require(all(images[images[g]] == g for g in range(G.size)), 'phi is not an involution')
    return images


def build(inst):
    G = Group(**inst['group'])
    ell = G.size
    phi = automorphism(G, G.index(inst['phi']['x']), G.index(inst['phi']['y']))
    a1, a2, b1, b2 = ([G.index(t) for t in inst[key]] for key in ('a1', 'a2', 'b1', 'b2'))
    for name, seed, source in (('b1', b1, a1), ('b2', b2, a2)):
        require(len(set(seed)) == 3 and sorted(seed) == sorted(phi[G.inv(g)] for g in source),
                f'{name} is not phi of the antipode of its seed')
    center = [g for g in range(ell) if all(G.mul(g, h) == G.mul(h, g) for h in range(ell))]
    require(len(center) == inst['center_order'], 'wrong centre order')
    image_mu = {G.mul(g, phi[g]) for g in range(ell)}
    admissible = sorted(z for z in center if phi[z] == z and z not in image_mu)
    require(admissible == sorted(G.index(z) for z in inst['admissible_twists']), 'wrong admissible twist list')
    z = G.index(inst['twist'])
    require(z in admissible, 'twist is not central, phi-fixed and outside the image of mu')
    theta = [G.mul(z, phi[G.inv(g)]) for g in range(ell)]

    def left(seed, transpose=False):
        # L[p] has a one at (p h, h); its transpose at (h, p h).
        return [word(G.mul(g, r) if transpose else G.mul(G.inv(g), r) for g in seed) for r in range(ell)]

    def right(seed, transpose=False):
        # R[p] has a one at (h p, h); its transpose at (h, h p).
        return [word(G.mul(r, g) if transpose else G.mul(r, G.inv(g)) for g in seed) for r in range(ell)]

    def rows(*blocks):
        return [sum(block[r] << (col * ell) for col, block in blocks if block) for r in range(ell)]

    A, B, C, D = left(a1), left(a2), right(b1), right(b2)
    hx = rows((0, A), (2, B), (4, right(b1, True))) + rows((1, A), (3, B), (4, right(b2, True)))
    hz = rows((0, C), (1, D), (4, left(a1, True))) + rows((2, C), (3, D), (4, left(a2, True)))
    n = 5 * ell
    pi = [BLOCK_IMAGE[q // ell] * ell + theta[q % ell] for q in range(n)]
    reps = [q for q in range(n) if q < pi[q]]
    return dict(G=G, ell=ell, n=n, hx=hx, hz=hz, pi=pi, theta=theta, reps=reps,
                partners=[pi[q] for q in reps])


def moved(row, pi):
    return word(pi[q] for q in support(row))


def folded_checks(case):
    reps, partners = case['reps'], case['partners']
    return [(word(i for i, q in enumerate(reps) if h >> q & 1),
             word(i for i, q in enumerate(partners) if h >> q & 1)) for h in case['hx']]


def tanner_girth(rows, n):
    """Shortest cycle in the bipartite graph of the check rows."""
    adj = [[] for _ in range(len(rows) + n)]
    for r, row in enumerate(rows):
        for q in support(row):
            adj[r].append(len(rows) + q)
            adj[len(rows) + q].append(r)
    best = None
    for start in range(len(rows)):
        dist, parent = {start: 0}, {start: -1}
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for w in adj[u]:
                if w not in dist:
                    dist[w], parent[w] = dist[u] + 1, u
                    queue.append(w)
                elif parent[u] != w:
                    length = dist[u] + dist[w] + 1
                    best = length if best is None else min(best, length)
    return best


def check_instance(inst):
    case = build(inst)
    ell, n, hx, hz, pi = case['ell'], case['n'], case['hx'], case['hz'], case['pi']
    parent, fold = inst['parent'], inst['fold']
    where = inst['id']

    require(all(popcount(x & z) % 2 == 0 for x in hx for z in hz), f'{where}: parent checks do not commute')
    require((parent['n'], parent['k']) == (n, n - rank(hx) - rank(hz)) and parent['k'] == ell,
            f'{where}: wrong parent n or k')
    require({popcount(h) for h in hx + hz} == {parent['check_weight']}, f'{where}: wrong parent check weight')
    require(tanner_girth(hx, n) == tanner_girth(hz, n) == parent['girth'], f'{where}: wrong parent girth')

    require(all(pi[q] != q and pi[pi[q]] == q for q in range(n)), f'{where}: pi is not a fixed-point-free involution')
    theta = case['theta']
    pairing = [theta[r] for r in range(ell)] + [ell + theta[r] for r in range(ell)]
    require(all(moved(hx[pairing[r]], pi) == hz[r] for r in range(2 * ell)),
            f'{where}: pi does not carry HX onto HZ row by row')

    checks = folded_checks(case)
    nf = len(case['reps'])
    require(all((popcount(x1 & z2) + popcount(z1 & x2)) % 2 == 0 for x1, z1 in checks for x2, z2 in checks),
            f'{where}: folded checks do not commute')
    stabs = [x | (z << nf) for x, z in checks]
    require((fold['n'], fold['k']) == (nf, nf - rank(stabs)) and 2 * fold['k'] == parent['k'],
            f'{where}: wrong fold n or fold k')
    weights = [popcount(x | z) for x, z in checks]
    require([min(weights), max(weights)] == fold['check_weight'], f'{where}: wrong fold check weight')
    degrees = [sum(1 for x, z in checks if (x | z) >> i & 1) for i in range(nf)]
    require([min(degrees), max(degrees)] == fold['qubit_degree'], f'{where}: wrong fold qubit degree')
    require(sum(popcount(x & z) for x, z in checks) == fold['y_positions'] and
            sum(weights) == fold['nonidentity_positions'], f'{where}: wrong Y positions count')

    logical = parent['logical']
    side, other = (hx, hz) if logical['side'] == 'X' else (hz, hx)
    v = word(logical['support'])
    require(logical['side'] in ('X', 'Z') and v and max(logical['support']) < n and
            len(set(logical['support'])) == popcount(v) == parent['upper_bound'] and
            all(popcount(v & h) % 2 == 0 for h in other) and not in_span(side, v),
            f'{where}: parent logical is not a nontrivial logical of the stated weight')
    u = moved(v, pi)
    require(all(popcount(u & h) % 2 == 0 for h in side) and not in_span(other, u),
            f'{where}: pi does not carry the parent logical to one of the other type')

    x, z = word(fold['logical']['x']), word(fold['logical']['z'])
    require((x | z) and (x | z) >> nf == 0 and popcount(x | z) == fold['upper_bound'] and
            all((popcount(x & gz) + popcount(z & gx)) % 2 == 0 for gx, gz in checks) and
            not in_span(stabs, x | (z << nf)),
            f'{where}: fold logical is not a nontrivial logical of the stated weight')
    return where


def validate(path=DEFAULT):
    doc = json.loads(Path(path).read_text())
    require(doc['schema'] == 'zsz-lp-fold-instances-v1', 'wrong schema')
    require([i['table_column'] for i in doc['instances']] == ['I', 'II'], 'expected table columns I and II')
    for inst in doc['instances']:
        check_instance(inst)
    return len(doc['instances'])


if __name__ == '__main__':
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT
    print('OK:', validate(path), 'halved ZSZ-LP instances rebuilt; every distance is an upper bound')
