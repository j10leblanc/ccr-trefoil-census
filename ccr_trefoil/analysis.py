"""Tests of the three claims in thesis §16.2 on the complete census."""
from __future__ import annotations

import itertools
from collections import Counter, defaultdict

import numpy as np

from .lattice import canonical, crossing_pairs_fast, crossings, determinant, steps

AXES = "xyz"


def cube_group(proper_only: bool = False):
    G = []
    for perm in itertools.permutations(range(3)):
        for sg in itertools.product((1, -1), repeat=3):
            M = np.zeros((3, 3), int)
            for i in range(3):
                M[i, perm[i]] = sg[i]
            if not proper_only or round(np.linalg.det(M)) == 1:
                G.append(M)
    return G


def transform(M, poly):
    return [tuple(int(x) for x in M @ np.array(v)) for v in poly]


def orbits(polys):
    """Classes under the 48 symmetries of the cube (rotations and reflections)."""
    G = cube_group()
    keys = set(polys)
    out = []
    while keys:
        k = min(keys)
        orb = {canonical(transform(M, polys[k])) for M in G}
        keys -= orb
        out.append((k, sorted(orb)))
    return out


def axis_of_steps(poly):
    return [next(a for a in range(3) if s[a]) for s in steps(poly)]


def axis_counts(poly):
    """Steps along each axis, sorted, e.g. (8, 8, 8) or (6, 8, 10)."""
    return tuple(sorted(Counter(axis_of_steps(poly)).values()))


def rotation_stabilizer(poly):
    k = canonical(poly)
    return [M for M in cube_group(True) if canonical(transform(M, poly)) == k]


def has_threefold(poly):
    I = np.eye(3, dtype=int)
    return any(not np.array_equal(M, I) and np.array_equal(M @ M @ M, I)
               for M in rotation_stabilizer(poly))


def three_crossing_diagrams(poly, views):
    """Distinct 3-crossing projections, keyed by which edge pairs cross."""
    out = {}
    for v in views:
        cp = crossing_pairs_fast(poly, v)
        if len(cp) == 3:
            d = tuple(sorted(cp))
            out.setdefault(d, v)
    return out


def passage_order_is_trefoil(poly, view):
    """Along the strand the six passages read a b c a b c."""
    cr = crossings(poly, view)
    ev = sorted([(c[0] + c[2], i) for i, c in enumerate(cr)] +
                [(c[1] + c[3], i) for i, c in enumerate(cr)])
    s = [i for _, i in ev]
    return len(cr) == 3 and s[:3] == s[3:] and len(set(s[:3])) == 3


def axis_pair_pattern(poly, diagram):
    ax = axis_of_steps(poly)
    return tuple(sorted("".join(sorted(AXES[ax[i]] + AXES[ax[j]])) for i, j in diagram))


def cut_works(diagram, cut, n=24):
    """Arcs [b0,b1), [b1,b2), [b2,b0): do the three crossings join A-B, B-C and C-A once each?"""
    b0, b1, b2 = cut

    def arc(e):
        e = (e - b0) % n
        return 0 if e < b1 - b0 else (1 if e < b2 - b0 else 2)

    return sorted(tuple(sorted((arc(i), arc(j)))) for i, j in diagram) == [(0, 1), (0, 2), (1, 2)]


def cut_statistics(diagram, n=24):
    """For every arc-length composition: (any cut works, fraction of cuts that work)."""
    res = defaultdict(list)
    for cut in itertools.combinations(range(n), 3):
        b0, b1, b2 = cut
        comp = tuple(sorted((b1 - b0, b2 - b1, n - b2 + b0)))
        res[comp].append(cut_works(diagram, cut, n))
    return {k: (any(v), float(np.mean(v))) for k, v in res.items()}


def equal_cuts_working(diagram, n=24):
    return sum(cut_works(diagram, (c, c + 8, c + 16), n) for c in range(8))


def det_check(poly, rng, k=3):
    return [determinant(poly, rng.normal(size=3)) for _ in range(k)]
