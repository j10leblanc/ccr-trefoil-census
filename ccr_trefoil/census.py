"""Build the complete set of 24-step trefoils on the simple cubic lattice.

Method
------
1. Start from one 24-step trefoil (SEED). It was found by annealing a large lattice trefoil
   down with BFACF moves; `anneal_seed()` reproduces that search.
2. Breadth-first search over every polygon reachable by plaquette moves (corner flips,
   crankshafts, and +/-2 moves), allowing lengths 24 and 26. Plaquette moves never pass the
   strand through itself, so every polygon reached is a trefoil of the seed's handedness.
3. Mirror (x -> -x) for the other handedness.

The search returns exactly 1664 polygons per handedness, the published count
(Janse van Rensburg & Rechnitzer 2011, p_24(3_1^+) = 1664), so the census is complete.
"""
from __future__ import annotations

import math
import random

from .lattice import (
    add,
    canonical,
    from_canonical,
    is_valid,
    length_zero_moves,
    minus2_moves,
    perp,
    plus2_moves,
    sub,
)

SEED = "000000020201010305030003040402020505020101040303"


def bfs_trefoils(seed_key: str = SEED, max_len: int = 26):
    """Return (set of canonical keys of all 24-step polygons reached, total states visited)."""
    p = from_canonical(seed_key)
    seen = {canonical(p)}
    frontier = [p]
    found24 = {canonical(p)}
    while frontier:
        nxt = []
        for q in frontier:
            nb = length_zero_moves(q) + minus2_moves(q)
            if len(q) + 2 <= max_len:
                nb += plus2_moves(q)
            for r in nb:
                k = canonical(r)
                if k not in seen:
                    seen.add(k)
                    nxt.append(r)
                    if len(r) == 24:
                        found24.add(k)
        frontier = nxt
    return found24, len(seen)


def mirror(poly):
    return [(-a, b, c) for a, b, c in poly]


def full_census():
    """All 3328 minimal trefoils (both handednesses) as {canonical key: vertex list}."""
    right, _ = bfs_trefoils()
    polys = {k: from_canonical(k) for k in right}
    for k in list(right):
        m = mirror(polys[k])
        polys[canonical(m)] = m
    return polys


# --------------------------------------------------------------- seed search
def _lattice_trefoil(scale: float = 3.0):
    """Round the curve (sin t + 2 sin 2t, cos t - 2 cos 2t, -sin 3t) onto Z^3."""
    pts = []
    for k in range(4000):
        t = 2 * math.pi * k / 4000
        p = (round(scale * (math.sin(t) + 2 * math.sin(2 * t))),
             round(scale * (math.cos(t) - 2 * math.cos(2 * t))),
             round(scale * -math.sin(3 * t)))
        if not pts or p != pts[-1]:
            pts.append(p)
    poly = [pts[0]]
    for p in pts[1:] + [pts[0]]:
        cur = poly[-1]
        while cur != p:
            for ax in range(3):
                if cur[ax] != p[ax]:
                    st = [0, 0, 0]
                    st[ax] = 1 if p[ax] > cur[ax] else -1
                    cur = add(cur, tuple(st))
                    poly.append(cur)
                    break
    poly = poly[:-1]
    out, idx = [], {}
    for v in poly:  # erase loops
        if v in idx:
            k = idx[v]
            for w in out[k + 1:]:
                idx.pop(w, None)
            out = out[:k + 1]
        else:
            idx[v] = len(out)
            out.append(v)
    return out


def anneal_seed(rng_seed: int = 7, max_iter: int = 3_000_000):
    """Shrink a large lattice trefoil to 24 steps with random BFACF moves."""
    rng = random.Random(rng_seed)
    p = _lattice_trefoil()
    it = 0
    while len(p) > 24 and it < max_iter:
        it += 1
        n = len(p)
        i = rng.randrange(n)
        q = None
        if rng.random() < (0.05 if n > 30 else 0.15):
            a, b = p[i], p[(i + 1) % n]
            dp = rng.choice(perp(sub(b, a)))
            na, nb = add(a, dp), add(b, dp)
            occ = set(p)
            if na not in occ and nb not in occ:
                q = p[:i + 1] + [na, nb] + p[i + 1:]
        else:
            ms = minus2_moves(p[i:] + p[:i])[:1] if rng.random() < 0.5 else []
            if ms:
                q = ms[0]
            else:
                z = length_zero_moves(p)
                q = rng.choice(z) if z else None
        if q is not None and is_valid(q):
            p = q
    return p
