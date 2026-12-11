# ccr-trefoil-census

The complete set of shortest knotted closed strands on the cubic lattice — all 3328 of them — and tests of the three-sector reading in *Causal Capacity Relativity*, thesis §16.2.

## The claim being tested

§16.2 treats a stable three-axis knot as a closed strand of writes. A node's coordinates are its running totals on the three axes, and each write moves exactly one total by ±1. The strand is therefore a closed polygon on the cubic lattice Z³, used here as the space of accumulated writes, not as a spatial grid. Diao's theorem says the shortest knotted such polygon has 24 steps and is a trefoil.

From there the thesis claims three things:

1. Twenty-four divides into three sectors of 8, so the sector weight 8/24 = 1/3 is exact.
2. The trefoil's three crossings are the three pairs of sectors: {x, y}, {y, z} and {z, x}.
3. The 24 nodes form one closed weave of three sectors.

The thesis does not say which 8 nodes make up a sector. This repository tests the two natural readings:

- **Reading 1:** a sector is the set of steps along one axis.
- **Reading 2:** a sector is a run of 8 consecutive steps.

## Results

Full output: [`results.md`](results.md). Every minimal trefoil is in [`data/minimal_trefoils.csv`](data/minimal_trefoils.csv).

**Census.** A breadth-first search over strand moves that never pass the strand through itself finds **1664** 24-step trefoils of one handedness, and **3328** with both. That matches the published count, so the census is complete. Every polygon gives knot determinant 3, which identifies a trefoil.

**Steps per axis: 8 / 8 / 8 is not forced.**

| steps along each axis | minimal trefoils | share |
|---|---|---|
| 8 / 8 / 8 | 2440 | 73.3% |
| 6 / 8 / 10 | 864 | 26.0% |
| 6 / 6 / 12 | 24 | 0.7% |

Diao's 24 does not by itself divide into three equal axis shares. A quarter of the shortest trefoils split their steps unevenly.

![axis counts](figures/axis_counts.png)

**Reading 1 fails.** Two parallel edges cannot cross in any projection, so every crossing joins edges along two different axes. Reading 1 therefore needs the three crossings to be xy, yz and zx, once each. Across 14,616 three-crossing diagrams of all 3328 minimal trefoils, **none** has that pattern. Usually all three crossings involve the same pair of axes.

**Reading 2 holds, but the 8 is not forced by the crossings.**
- In **every** three-crossing diagram of every minimal trefoil, at least 2 of the 8 ways to cut the strand into three runs of 8 put the three crossings on run pairs A–B, B–C and C–A, once each.
- Equal runs work most often: 57% of equal cuts, against 52% for 7/8/9 and 37% for 6/8/10.
- Every split shown in the figure below works on every diagram. So the crossing structure supports three runs, but it does not single out runs of exactly 8. The 8 comes from dividing 24 into three equal parts.

![cut compositions](figures/cut_compositions.png)

**Threefold symmetry.** Forty minimal trefoils (1.2%) are carried onto themselves by a rotation about a body diagonal. That rotation cycles x → y → z and moves every node 8 places along the strand. All 40 are 8 / 8 / 8. In these, the three runs of 8 are congruent copies mapped onto one another, so the three sectors are fixed by the symmetry rather than chosen.

![threefold trefoil](figures/threefold_trefoil.png)

## What this means for §16.2

- "Twenty-four divides into three sectors of 8" does not follow from Diao's theorem if a sector means an axis.
- It is consistent with Diao's theorem if a sector means a run of 8 consecutive nodes. Under that reading every minimal trefoil admits it, and the three crossings join the three pairs of runs.
- It is forced only for the 40 threefold-symmetric minimal trefoils.
- Read as axes, the crossing claim ({x, y}, {y, z}, {z, x}) fails on every diagram found.

## Method

- **Seed.** One 24-step trefoil, found by rounding the curve (sin t + 2 sin 2t, cos t − 2 cos 2t, −sin 3t) onto Z³ and shrinking it with random strand moves (`census.anneal_seed`). It is stored as `census.SEED`.
- **Census.** Starting from the seed, a breadth-first search applies every move that changes one unit square of the strand: corner flips, crankshafts, and adding or removing a two-step bump. It allows lengths 24 and 26. None of these moves passes the strand through itself, so the knot type is preserved. 137,792 polygons are visited. Mirroring gives the other handedness.
- **Polygon identity.** Two polygons count as the same if one is a translation of the other, whatever node the listing starts on and whichever way it runs (the convention of the published count).
- **Diagrams.** For each of the 75 classes under the 48 symmetries of the cube, 4000 random projection directions are tried, and every distinct projection with exactly three crossings is kept. Each one is checked to read a b c a b c along the strand with determinant 3. Counts are weighted by class size.

**Not re-proved here:** Diao's lower bound, that no knotted polygon has fewer than 24 steps. Checking it would mean enumerating every closed lattice polygon up to 22 steps.

## Run

```bash
pip install -e ".[test]"
python scripts/run_all.py     # about 2 minutes: census, analysis, figures, results.md, data/
pytest -q                     # 9 tests, about 1 minute
```

## Data format

`data/minimal_trefoils.csv` has one row per minimal trefoil. The `steps` column is the 24 steps as letters: `x`, `y`, `z` for +1 and `X`, `Y`, `Z` for −1. The other columns give the sorted steps per axis, the number of cube rotations that map the polygon to itself, and whether it has threefold symmetry.

## References

- Y. Diao, "Minimal knotted polygons on the cubic lattice", *J. Knot Theory Ramifications* 2 (1993) 413–425.
- E. J. Janse van Rensburg and A. Rechnitzer, "Minimal knotted polygons in cubic lattices", arXiv:1107.2162 (2011).
- *Causal Capacity Relativity*, thesis draft 037, §16.2.
