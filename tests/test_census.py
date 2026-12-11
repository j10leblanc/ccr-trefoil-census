from collections import Counter

import numpy as np
import pytest

from ccr_trefoil import analysis as A
from ccr_trefoil.census import SEED, bfs_trefoils, full_census
from ccr_trefoil.lattice import (
    canonical,
    determinant,
    from_canonical,
    is_valid,
    length_zero_moves,
    minus2_moves,
    plus2_moves,
)


@pytest.fixture(scope="module")
def census():
    return full_census()


def test_canonical_ignores_start_direction_and_translation():
    p = from_canonical(SEED)
    k = canonical(p)
    assert canonical(p[5:] + p[:5]) == k
    assert canonical(p[::-1]) == k
    assert canonical([(x + 3, y - 7, z + 1) for x, y, z in p]) == k


def test_moves_keep_polygon_self_avoiding():
    p = from_canonical(SEED)
    for q in length_zero_moves(p) + plus2_moves(p) + minus2_moves(p):
        assert is_valid(q)


def test_seed_is_a_24_step_trefoil():
    p = from_canonical(SEED)
    assert len(p) == 24 and is_valid(p)
    rng = np.random.default_rng(0)
    assert [determinant(p, rng.normal(size=3)) for _ in range(5)] == [3] * 5


def test_census_matches_published_count(census):
    right, _ = bfs_trefoils()
    assert len(right) == 1664  # Janse van Rensburg & Rechnitzer 2011
    assert len(census) == 3328


def test_axis_counts(census):
    c = Counter(A.axis_counts(p) for p in census.values())
    assert c == {(8, 8, 8): 2440, (6, 8, 10): 864, (6, 6, 12): 24}


def test_threefold_polygons_are_8_8_8(census):
    c3 = [p for p in census.values() if A.has_threefold(p)]
    assert len(c3) == 40
    assert all(A.axis_counts(p) == (8, 8, 8) for p in c3)


def test_cut_works_on_textbook_pattern():
    # crossings between edges (1,9), (5,17), (13,21): runs 0-7, 8-15, 16-23
    assert A.cut_works(((1, 9), (5, 17), (13, 21)), (0, 8, 16))
    assert not A.cut_works(((1, 3), (5, 17), (13, 21)), (0, 8, 16))


def test_reading_1_fails_on_sample(census):
    views = np.random.default_rng(5).normal(size=(600, 3))
    keys = sorted(census)[::200]
    for k in keys:
        for d in A.three_crossing_diagrams(census[k], views):
            assert A.axis_pair_pattern(census[k], d) != ("xy", "xz", "yz")


def test_reading_2_holds_on_sample(census):
    views = np.random.default_rng(6).normal(size=(600, 3))
    keys = sorted(census)[::200]
    for k in keys:
        for d in A.three_crossing_diagrams(census[k], views):
            assert A.equal_cuts_working(d) >= 2
