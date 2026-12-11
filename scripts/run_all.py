"""Build the census, run every test of §16.2, write data/, figures/ and results.md.

    python scripts/run_all.py
"""
from __future__ import annotations

import pathlib
import sys
import time
from collections import Counter, defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from ccr_trefoil import analysis as A  # noqa: E402
from ccr_trefoil.census import bfs_trefoils, full_census  # noqa: E402
from ccr_trefoil.lattice import DIRS, determinant, steps  # noqa: E402

N_VIEWS = 4000
SERIES = ["#257de0", "#f47230", "#00b894"]
INK, INK2, GRID = "#1a1a1a", "#6b6b6b", "#e6e6e6"
plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "savefig.dpi": 160, "legend.frameon": False,
})
(ROOT / "figures").mkdir(exist_ok=True)
(ROOT / "data").mkdir(exist_ok=True)
t0 = time.time()
lines: list[str] = []


def say(s=""):
    print(s, flush=True)
    lines.append(s)


# ------------------------------------------------------------------ census
right, visited = bfs_trefoils()
polys = full_census()
say("## 1. Census")
say("")
say(f"- Polygons visited (lengths 24 and 26, one handedness): {visited}")
say(f"- 24-step trefoils, one handedness: **{len(right)}** (published: 1664)")
say(f"- Both handednesses: **{len(polys)}** (published: 3328)")
rng = np.random.default_rng(1)
bad = [k for k, p in list(polys.items()) if sorted(A.det_check(p, rng))[1] != 3]
say(f"- Knot determinant 3 (trefoil) in a majority of three random projections: "
    f"{len(polys) - len(bad)} of {len(polys)}")
orbs = A.orbits(polys)
say(f"- Classes under the 48 cube symmetries: {len(orbs)}")
say("")

# ------------------------------------------------------------- axis counts
ax_count = Counter(A.axis_counts(p) for p in polys.values())
say("## 2. Steps along each axis")
say("")
say("| steps per axis (sorted) | polygons | share |")
say("|---|---|---|")
for k in sorted(ax_count, key=lambda k: -ax_count[k]):
    say(f"| {k[0]} / {k[1]} / {k[2]} | {ax_count[k]} | {ax_count[k]/len(polys):.1%} |")
say("")

# ---------------------------------------------------------------- symmetry
stab = Counter()
c3_keys = []
for k, orb in orbs:
    s = len(A.rotation_stabilizer(polys[k]))
    stab[s] += len(orb)
    if A.has_threefold(polys[k]):
        c3_keys += orb
c3_axes = Counter(A.axis_counts(polys[k]) for k in c3_keys)
say("## 3. Rotational symmetry")
say("")
say("| rotations of the cube that map the polygon to itself | polygons |")
say("|---|---|")
for s in sorted(stab):
    say(f"| {s} | {stab[s]} |")
say("")
say(f"- With a threefold rotation (a body diagonal, cycling x → y → z): **{len(c3_keys)}**; "
    f"steps per axis in all of them: {dict(c3_axes)}")


def index_shift(poly, M):
    q = A.transform(M, poly)
    n = len(poly)
    for s in range(n):
        t = tuple(poly[s][i] - q[0][i] for i in range(3))
        if all(tuple(q[i][j] + t[j] for j in range(3)) == poly[(i + s) % n] for i in range(n)):
            return s
    return None


shifts = Counter()
I3 = np.eye(3, dtype=int)
for k in c3_keys:
    for M in A.rotation_stabilizer(polys[k]):
        if not np.array_equal(M, I3) and np.array_equal(M @ M @ M, I3):
            shifts[index_shift(polys[k], M)] += 1
say(f"- The threefold rotation moves each node {sorted(shifts)} places along the strand "
    "(counts: " + ", ".join(f"{s}: {c}" for s, c in sorted(shifts.items())) + ")")
say("")

# -------------------------------------------------------------- crossings
views = np.random.default_rng(3).normal(size=(N_VIEWS, 3))
pattern = Counter()
order_ok = Counter()
eq_cuts = Counter()
comp_any = defaultdict(float)
comp_frac = defaultdict(float)
n_diag_w = 0
n_diag_distinct = 0
poly_with_diag = 0
for k, orb in orbs:
    p = polys[k]
    w = len(orb)
    diags = A.three_crossing_diagrams(p, views)
    poly_with_diag += w * (len(diags) > 0)
    for d, v in diags.items():
        n_diag_distinct += 1
        n_diag_w += w
        order_ok[A.passage_order_is_trefoil(p, v) and determinant(p, v) == 3] += w
        pattern[A.axis_pair_pattern(p, d)] += w
        eq_cuts[A.equal_cuts_working(d)] += w
        for comp, (anyw, frac) in A.cut_statistics(d).items():
            comp_any[comp] += w * anyw
            comp_frac[comp] += w * frac

say("## 4. Crossings")
say("")
say(f"- Projection directions sampled per class: {N_VIEWS}")
say(f"- Polygons with at least one 3-crossing projection: {poly_with_diag} of {len(polys)}")
say(f"- Distinct 3-crossing diagrams: {n_diag_distinct} on class representatives, "
    f"{n_diag_w} counted over all polygons")
say(f"- Diagrams that read a b c a b c along the strand with determinant 3: "
    f"{order_ok[True]} of {n_diag_w}")
say("")
say("### Reading 1: a sector is the set of steps along one axis")
say("")
say("Every crossing joins edges along two different axes, since parallel edges cannot cross. "
    "The reading needs the three crossings to be xy, yz and zx, once each.")
say("")
say("| axis pairs of the three crossings | diagrams |")
say("|---|---|")
for pat, c in pattern.most_common():
    say(f"| {', '.join(pat)} | {c} |")
r1 = pattern.get(("xy", "xz", "yz"), 0)
say("")
say(f"- xy, yz, zx once each: **{r1} of {n_diag_w}**")
say("")
say("### Reading 2: a sector is a run of 8 consecutive steps")
say("")
say("Cut the strand into three runs of 8 steps. There are 8 such cuts. The reading needs the "
    "three crossings to join runs A–B, B–C and C–A, once each.")
say("")
say("| equal cuts (of 8) that work | diagrams |")
say("|---|---|")
for c in sorted(eq_cuts):
    say(f"| {c} | {eq_cuts[c]} |")
none = eq_cuts.get(0, 0)
say("")
say(f"- Diagrams with no working equal cut: **{none} of {n_diag_w}**")
say("")
say("Every split into three runs, compared (top 12 by mean fraction of cuts that work):")
say("")
say("| run lengths | diagrams where some cut works | mean fraction of cuts that work |")
say("|---|---|---|")
comps = sorted(comp_frac, key=lambda c: -comp_frac[c])
for c in comps[:12]:
    say(f"| {c[0]} / {c[1]} / {c[2]} | {comp_any[c]/n_diag_w:.1%} | {comp_frac[c]/n_diag_w:.3f} |")
say("")
say(f"Run time: {time.time()-t0:.0f} s")

# ------------------------------------------------------------------ data
with open(ROOT / "data" / "minimal_trefoils.csv", "w") as f:
    f.write("steps,axis_counts,rotation_stabilizer,threefold\n")
    c3set = set(c3_keys)
    for k in sorted(polys):
        p = polys[k]
        st = "".join("xXyYzZ"[DIRS.index(d)] for d in steps(p))
        f.write(f"{st},{'/'.join(map(str, A.axis_counts(p)))},"
                f"{len(A.rotation_stabilizer(p))},{int(k in c3set)}\n")

# --------------------------------------------------------------- figures
fig, ax = plt.subplots(figsize=(6.4, 3.4))
cats = sorted(ax_count, key=lambda k: -ax_count[k])
labels = [f"{a} / {b} / {c}" for a, b, c in cats]
vals = [ax_count[c] for c in cats]
bars = ax.barh(labels[::-1], vals[::-1], color=SERIES[0], height=0.55)
for b, v in zip(bars, vals[::-1]):
    ax.text(b.get_width() + 30, b.get_y() + b.get_height() / 2, f"{v}  ({v/len(polys):.0%})",
            va="center", color=INK, fontsize=9)
ax.set_xlim(0, max(vals) * 1.25)
ax.set_xlabel("minimal trefoils (of 3328)")
ax.set_ylabel("steps along each axis")
ax.grid(axis="x", color=GRID, lw=0.6)
ax.set_axisbelow(True)
ax.set_title("8 / 8 / 8 is the most common split, not the only one", loc="left", fontsize=10)
fig.tight_layout()
fig.savefig(ROOT / "figures" / "axis_counts.png")
plt.close(fig)

fig, ax = plt.subplots(figsize=(6.4, 4.2))
top = comps[:12]
vals = [comp_frac[c] / n_diag_w for c in top]
labs = [f"{a} / {b} / {c}" for a, b, c in top]
cols = [SERIES[0] if c == (8, 8, 8) else "#9dc8f7" for c in top]
bars = ax.barh(labs[::-1], vals[::-1], color=cols[::-1], height=0.6)
for b, v in zip(bars, vals[::-1]):
    ax.text(b.get_width() + 0.008, b.get_y() + b.get_height() / 2, f"{v:.2f}",
            va="center", fontsize=9, color=INK)
ax.set_xlim(0, max(vals) * 1.18)
ax.set_xlabel("mean fraction of cuts whose three crossings join A–B, B–C, C–A")
ax.set_ylabel("run lengths")
ax.grid(axis="x", color=GRID, lw=0.6)
ax.set_axisbelow(True)
ax.set_title("Equal runs work most often; every split shown works on every diagram",
             loc="left", fontsize=10)
fig.tight_layout()
fig.savefig(ROOT / "figures" / "cut_compositions.png")
plt.close(fig)

# threefold example, coloured by run of 8, seen down the body diagonal and obliquely
k3 = min(c3_keys)
p3 = np.array(polys[k3], float)
p3 -= p3.mean(0)
M3 = next(M for M in A.rotation_stabilizer(polys[k3])
          if not np.array_equal(M, I3) and np.array_equal(M @ M @ M, I3))
axis = np.array(M3, float)
w_, V_ = np.linalg.eig(axis)
d3 = np.real(V_[:, np.argmin(np.abs(w_ - 1))])
fig = plt.figure(figsize=(9, 4.4))
for j, (view, title) in enumerate([(d3, "down the threefold axis"),
                                   (np.array([0.35, -0.8, 0.5]), "oblique")]):
    axx = fig.add_subplot(1, 2, j + 1)
    v = view / np.linalg.norm(view)
    t = np.array([1.0, 0, 0]) if abs(v[0]) < 0.9 else np.array([0, 1.0, 0])
    e1 = np.cross(v, t)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(v, e1)
    P2 = np.stack([p3 @ e1, p3 @ e2], 1)
    H = p3 @ v
    segs = []
    for i in range(24):
        a, b = P2[i], P2[(i + 1) % 24]
        segs.append(((H[i] + H[(i + 1) % 24]) / 2, i, a, b))
    for h, i, a, b in sorted(segs):  # paint back to front with a surface halo
        ha, hb = a + 0.2 * (b - a), b - 0.2 * (b - a)  # halo spares the joints
        axx.plot([ha[0], hb[0]], [ha[1], hb[1]], color="white", lw=9, solid_capstyle="butt")
        axx.plot([a[0], b[0]], [a[1], b[1]], color=SERIES[i // 8], lw=3.2,
                 solid_capstyle="round")
    for i in (0, 8, 16):
        axx.plot(*P2[i], "o", color=INK, ms=5, zorder=5)
    axx.set_aspect("equal")
    axx.axis("off")
    axx.set_title(title, fontsize=10, color=INK2)
from matplotlib.lines import Line2D  # noqa: E402
fig.legend([Line2D([], [], color=c, lw=3) for c in SERIES] +
           [Line2D([], [], marker="o", color=INK, lw=0)],
           ["steps 1–8", "steps 9–16", "steps 17–24", "cut points"],
           loc="lower center", ncol=4)
fig.suptitle("A minimal trefoil with threefold symmetry: three congruent runs of 8",
             x=0.02, ha="left", fontsize=10)
fig.tight_layout(rect=(0, 0.08, 1, 0.95))
fig.savefig(ROOT / "figures" / "threefold_trefoil.png")
plt.close(fig)

(ROOT / "results.md").write_text("# Results\n\nGenerated by `scripts/run_all.py`.\n\n"
                                 + "\n".join(lines) + "\n")
