"""[Deposit] the figure fig_visits.pdf. Paper: "Non-periodic perpendicular billiards in rational polygons of every odd denominator N >= 15". Research name: probes/s1078_fig_visits.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under odd_polygons/) and this paragraph. Run through run_all.py; the usage lines below are the research repo's. Bracketed IDs and section marks (§sNNN) refer to the project's internal ledgers.

s1078 (paper O referee B, B9(i)): the four visits of Theorem C's proof, drawn in the ear E with the base V0V2 horizontal.

  (a) a path from [h0, h1) (word W1): S6 -(σ0σ1)-> S2 -(σ0)-> S4 -(σ1σ0σ1)-> S6, returning at u - h0;
  (b) a path from [0, h0) (word W0): the same with the loop S4 -(σ1σ0)-> S4 inserted, returning at u + h1 - h0.
Each passage across Δ (Lemma `lem:mirror`) is drawn as a dotted arc below the base from the exit point p to the mirror point 1 - p.
CONTROLS (asserted): the paths are TRACED as billiard paths in E (reflection in σ0, σ1; the mirror base on V0V2), not drawn from the
formulas; the visit letters equal the proof's (σ0σ1, σ0, [σ1σ0,] σ1σ0σ1); the return points equal u - h0 and u + 4 sin²θ h1 (1e-12).
Not pre-registered: a figure. PRIOR ART: probes/s1076_fig_ear.py (style). DATA: none.
Output: figs/fig_visits.pdf (+ .png), copied to tex/oddpoly/fig_visits.pdf.
Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1078_fig_visits.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = odd_polygons/)
import math
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                       # noqa: E402
from matplotlib.patches import FancyArrowPatch       # noqa: E402

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["mathtext.fontset"] = "cm"
plt.rcParams["font.size"] = 8

TH = 0.15
s, c = math.sin, math.cos
V0, V2 = (0.0, 0.0), (1.0, 0.0)
LV01 = c(TH) / s(4 * TH)
V1 = (LV01 * s(3 * TH), LV01 * c(3 * TH))
H1 = s(2 * TH) / s(6 * TH)
H0 = 1 / (1 + 2 * c(2 * TH))
EAR = '#dbe8f5'
COL = {'01': '#1f77b4', '0': '#d62728', '10': '#2ca02c', '101': '#9467bd'}     # by visit: first, second, third, fourth
STATE = {6: '$S_6$', 2: '$S_2$', 4: '$S_4$'}


def hit(p, v, a, b):
    """parameter t > 0 where p + t v meets segment ab (and the position along ab), or None"""
    ex, ey = b[0] - a[0], b[1] - a[1]
    den = v[0] * ey - v[1] * ex
    if abs(den) < 1e-15:
        return None
    wx, wy = a[0] - p[0], a[1] - p[1]
    t = (wx * ey - wy * ex) / den
    r = (wx * v[1] - wy * v[0]) / den
    return (t, r) if t > 1e-12 and -1e-12 < r < 1 + 1e-12 else None


def reflect(v, a, b):
    ex, ey = b[0] - a[0], b[1] - a[1]
    n = math.hypot(ex, ey)
    ex, ey = ex / n, ey / n
    d = v[0] * ex + v[1] * ey
    return (2 * d * ex - v[0], 2 * d * ey - v[1])


def state_of(v):
    ang = math.atan2(v[1], abs(v[0]))
    k = round(ang / TH)
    assert abs(ang - k * TH) < 1e-9 and k in (2, 4, 6), (ang, k)
    sense = 'V0' if v[0] < 0 else 'V2'
    assert (k, sense) in ((6, 'V0'), (2, 'V0'), (4, 'V2')), (k, sense)
    return k


def trace(u):
    """the cycle from S6 at u back to S6: list of visits (entry point, polyline, letters, exit point)"""
    p, v = (u, 0.0), (-c(6 * TH), s(6 * TH))
    visits = []
    while True:
        k = state_of(v)
        pts, letters = [p], ''
        while True:
            cand = [(hit(p, v, V0, V1), 0), (hit(p, v, V1, V2), 1), (hit(p, v, V0, V2), 'b')]
            cand = [(h[0], side) for h, side in cand if h is not None]
            t, side = min(cand)
            p = (p[0] + t * v[0], p[1] + t * v[1])
            pts.append(p)
            if side == 'b':
                break
            letters += str(side)
            v = reflect(v, *((V0, V1) if side == 0 else (V1, V2)))
        visits.append((k, pts, letters, p[0]))
        p, v = (1 - p[0], 0.0), (v[0], -v[1])          # the mirror base
        if state_of(v) == 6:
            return visits, p[0]


def panel(ax, u, title):
    vis, ret = trace(u)
    ax.fill([V0[0], V1[0], V2[0]], [V0[1], V1[1], V2[1]], color=EAR, lw=0)
    ax.plot([V0[0], V1[0], V2[0], V0[0]], [V0[1], V1[1], V2[1], V0[1]], color='k', lw=0.8)
    for i, (k, pts, letters, ex) in enumerate(vis):
        col = COL[letters]
        ax.plot([q[0] for q in pts], [q[1] for q in pts], color=col, lw=1.0)
        ax.plot([pts[0][0]], [0], 'o', ms=2.2, color=col)
        ax.annotate(STATE[k], (pts[0][0], -0.025 - 0.13 * (i % 2)), ha='center', va='top', color=col, fontsize=7)
        arc = FancyArrowPatch((ex, 0), (1 - ex, 0), connectionstyle=f"arc3,rad={-0.3 if ex > 0.5 else 0.3}",
                              arrowstyle='->', mutation_scale=6, lw=0.6, ls=':', color=col)
        ax.add_patch(arc)
    ax.annotate(r'across $\Delta$: $p \mapsto 1 - p$', (0.5, -0.30), ha='center', fontsize=7)
    ax.annotate('$V_0$', (-0.07, -0.02)); ax.annotate('$V_2$', (1.01, -0.02)); ax.annotate('$V_1$', (V1[0] - 0.02, V1[1] + 0.03))
    ax.annotate(r'$\sigma_0$', (V1[0] * 0.45 - 0.08, V1[1] * 0.45)); ax.annotate(r'$\sigma_1$', (0.5 * (V1[0] + 1) + 0.03, 0.5 * V1[1]))
    ax.set_title(title, fontsize=8)
    ax.set_aspect('equal'); ax.axis('off')
    ax.set_xlim(-0.1, 1.1); ax.set_ylim(-0.34, V1[1] + 0.08)
    return vis, ret


def main():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.2, 3.3))
    uA, uB = 0.5 * (H0 + H1), 0.45 * H0
    vA, rA = panel(a1, uA, r'(a) from $[h_0, h_1)$: $W_1$, three visits')
    vB, rB = panel(a2, uB, r'(b) from $[0, h_0)$: $W_0$, four visits')
    assert [x[2] for x in vA] == ['01', '0', '101'], [x[2] for x in vA]
    assert [x[2] for x in vB] == ['01', '0', '10', '101'], [x[2] for x in vB]
    assert abs(rA - (uA - H0)) < 1e-12 and abs(rB - (uB + 4 * s(TH) ** 2 * H1)) < 1e-12, (rA, rB)
    fig.savefig('figs/fig_visits.pdf', bbox_inches='tight', pad_inches=0.02)
    fig.savefig('figs/fig_visits.png', dpi=160, bbox_inches='tight', pad_inches=0.02)
    print('ok: letters', [x[2] for x in vA], [x[2] for x in vB], 'returns', round(rA, 6), round(rB, 6))


if __name__ == '__main__':
    main()
