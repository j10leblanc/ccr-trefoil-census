"""Self-avoiding polygons on Z^3: moves, canonical form, knot invariants from projections."""
from __future__ import annotations

import math
import random

import numpy as np

DIRS = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
DIDX = {d: i for i, d in enumerate(DIRS)}


def add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def neg(a):
    return (-a[0], -a[1], -a[2])


def perp(d):
    return [e for e in DIRS if e[0] * d[0] + e[1] * d[1] + e[2] * d[2] == 0]


def steps(poly):
    n = len(poly)
    return [sub(poly[(i + 1) % n], poly[i]) for i in range(n)]


def is_valid(poly):
    n = len(poly)
    if len(set(poly)) != n:
        return False
    return all(sum(abs(c) for c in s) == 1 for s in steps(poly))


def canonical(poly) -> str:
    """Polygon up to translation, rotation of start, and orientation: minimal step string."""
    s = [DIDX[d] for d in steps(poly)]
    n = len(s)
    r = [x ^ 1 for x in reversed(s)]  # reversed walk, each step negated (0<->1, 2<->3, 4<->5)
    best = None
    for seq in (s, r):
        dbl = seq + seq
        for i in range(n):
            cand = bytes(dbl[i:i + n])
            if best is None or cand < best:
                best = cand
    return best.hex()


def from_canonical(key: str):
    seq = list(bytes.fromhex(key))
    p = [(0, 0, 0)]
    for k in seq[:-1]:
        p.append(add(p[-1], DIRS[k]))
    return p


def length_zero_moves(poly):
    """All polygons one corner flip or one crankshaft away (length preserved)."""
    n = len(poly)
    occ = set(poly)
    out = []
    for i in range(n):
        a, b, c = poly[i - 1], poly[i], poly[(i + 1) % n]
        d1, d2 = sub(b, a), sub(c, b)
        if d1 != d2 and d1 != neg(d2):  # corner: flip b -> a + d2
            nb = add(a, d2)
            if nb not in occ:
                q = list(poly)
                q[i] = nb
                out.append(q)
        # crankshaft on U: a -> b -> c -> e with b-a = d, c-b = e1, e-c = -d
        e = poly[(i + 2) % n]
        d3 = sub(e, c)
        if d3 == neg(d1) and d2 != d1 and d2 != neg(d1):
            for dp in perp(d2):
                if dp == d1:
                    continue
                nb, nc = add(a, dp), add(e, dp)
                if nb not in occ and nc not in occ:
                    q = list(poly)
                    q[i] = nb
                    q[(i + 1) % n] = nc
                    out.append(q)
    return out


def plus2_moves(poly):
    n = len(poly)
    occ = set(poly)
    out = []
    for i in range(n):
        a, b = poly[i], poly[(i + 1) % n]
        for dp in perp(sub(b, a)):
            na, nb = add(a, dp), add(b, dp)
            if na not in occ and nb not in occ:
                out.append(poly[:i + 1] + [na, nb] + poly[i + 1:])
    return out


def minus2_moves(poly):
    n = len(poly)
    out = []
    if n <= 4:
        return out
    for i in range(n):
        a, b, c, e = poly[i], poly[(i + 1) % n], poly[(i + 2) % n], poly[(i + 3) % n]
        if sub(b, a) == neg(sub(e, c)) and sub(c, b) == sub(e, a):
            j, k = (i + 1) % n, (i + 2) % n
            out.append([p for t, p in enumerate(poly) if t not in (j, k)])
    return out


# ------------------------------------------------------------------ projections
def _frame(v):
    v = np.asarray(v, float)
    v = v / np.linalg.norm(v)
    t = np.array([1.0, 0, 0]) if abs(v[0]) < 0.9 else np.array([0, 1.0, 0])
    e1 = np.cross(v, t)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(v, e1)
    return v, e1, e2


def crossings(poly, view):
    """Crossings of the projection along `view`.

    Returns list of (i, j, ti, tj, sign) with edge i over edge j at parameters ti, tj,
    and sign the right-hand crossing sign.
    """
    v, e1, e2 = _frame(view)
    P = np.asarray(poly, float)
    n = len(P)
    Q = np.stack([P @ e1, P @ e2], 1)
    H = P @ v  # height toward viewer
    res = []
    for i in range(n):
        a0, a1 = Q[i], Q[(i + 1) % n]
        for j in range(i + 2, n):
            if i == 0 and j == n - 1:
                continue
            b0, b1 = Q[j], Q[(j + 1) % n]
            r, s = a1 - a0, b1 - b0
            den = r[0] * s[1] - r[1] * s[0]
            if abs(den) < 1e-12:
                continue
            w = b0 - a0
            t = (w[0] * s[1] - w[1] * s[0]) / den
            u = (w[0] * r[1] - w[1] * r[0]) / den
            if 1e-9 < t < 1 - 1e-9 and 1e-9 < u < 1 - 1e-9:
                hi = H[i] + t * (H[(i + 1) % n] - H[i])
                hj = H[j] + u * (H[(j + 1) % n] - H[j])
                over, under, to, tu = (i, j, t, u) if hi > hj else (j, i, u, t)
                ro = Q[(over + 1) % n] - Q[over]
                ru = Q[(under + 1) % n] - Q[under]
                sign = 1 if (ro[0] * ru[1] - ro[1] * ru[0]) < 0 else -1
                res.append((over, under, to, tu, sign))
    return res


def determinant(poly, view):
    """|Alexander polynomial at t = -1| from the diagram along `view` (3 for a trefoil)."""
    cr = crossings(poly, view)
    m = len(cr)
    if m == 0:
        return 1
    # break the curve at each undercrossing to get arcs
    unders = sorted(((c[1] + c[3]), k) for k, c in enumerate(cr))
    pos = [u for u, _ in unders]

    def arc_of(param):  # arc index containing curve parameter `param`
        import bisect
        k = bisect.bisect_right(pos, param) % m
        return k  # arc k runs from under-point k-1 to under-point k

    M = np.zeros((m, m))
    for row, (pu, k) in enumerate(unders):
        over, under, to, tu, s = cr[k]
        a_over = arc_of(over + to)
        a_in = row  # arc ending at this under-point
        a_out = (row + 1) % m
        M[row, a_over] += 2
        M[row, a_in] -= 1
        M[row, a_out] -= 1
    return int(round(abs(np.linalg.det(M[1:, 1:]))))


def writhe(poly, view):
    return sum(c[4] for c in crossings(poly, view))


def crossing_pairs_fast(poly, view):
    """Vectorized: list of (edge_i, edge_j) index pairs that cross in the projection."""
    v, e1, e2 = _frame(view)
    P = np.asarray(poly, float)
    n = len(P)
    A = np.stack([P @ e1, P @ e2], 1)
    B = np.roll(A, -1, axis=0)
    I, J = np.triu_indices(n, 2)
    keep = ~((I == 0) & (J == n - 1))
    I, J = I[keep], J[keep]
    r = B[I] - A[I]
    s = B[J] - A[J]
    den = r[:, 0] * s[:, 1] - r[:, 1] * s[:, 0]
    w = A[J] - A[I]
    with np.errstate(divide="ignore", invalid="ignore"):
        t = (w[:, 0] * s[:, 1] - w[:, 1] * s[:, 0]) / den
        u = (w[:, 0] * r[:, 1] - w[:, 1] * r[:, 0]) / den
    ok = (np.abs(den) > 1e-12) & (t > 1e-9) & (t < 1 - 1e-9) & (u > 1e-9) & (u < 1 - 1e-9)
    return list(zip(I[ok].tolist(), J[ok].tolist()))
