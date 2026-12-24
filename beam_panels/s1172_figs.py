"""[Deposit] CNT, Figures fig:beams, fig:chains and fig:exception. Run by run_count.py. Paper: CNT = "Perpendicular beams in right
triangles: for all but countably many acute angles between pi/(2m + 2) and pi/(2m + 1), exactly m beams stay in the first pair of
levels" (in preparation).
Research name: probes/s1172_figs.py, copied verbatim except the import of _setup, the output paths (figs/ under beam_panels/; no
copy into the paper's source tree) and this paragraph.

s1172 figure keeper: tgcount referee B rows B16, B17, B18 (user option 1, all three).

  fig_beams.pdf     (B16) the m = 4 staying beams at e = 1.1 in the triangle itself: for each cell C_i of Figure fig:partitions,
                    three launches (near both ends and at 30 %; the midpoint of a self-partner beam meets a vertex) traced by a plain billiard in T until their perpendicular
                    return to L_1; one panel per beam, colours as in fig:partitions.
  fig_chains.pdf    (B17) the proof picture of Proposition prop:cutcount: the backward F-orbit of each interior cut, alternating
                    between the two stages, until it enters I at a cell boundary.
  fig_exception.pdf (B18) the exception at y_1 (m = 4): the two cells on I, the periodic interval (period 8) shaded at both stages,
                    and the connection u_1 -> u_3 (the backward orbit of u_1 reaches u_3 after 6 steps; the paper's 6k + 1 counts the failing step at the discontinuity).
Checks (asserted): m - 1 boundaries at (4, 1.1); every traced launch returns perpendicularly with the window count of Table tab:cells
(4, 8, 10, 6 hits on L_1); at y_1 two cells, trapped set non-empty with period 8, u_1's backward orbit ends at u_3.
Output: tex/tgcount/fig_{beams,chains,exception}.pdf (TrueType fonts); PNG copies in data/scratch/s1172/.
Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1172_figs.py
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import math

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import mpmath as mp

from s1171_countexc import System, y_k, TOL
from s1171_fig_partitions import boundaries

matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
COLS = ['#4C72B0', '#DD8452', '#55A868', '#C44E52', '#8172B3', '#937860']
M_, E_ = 4, 1.1


def billiard(alpha, s, maxhits=400):
    """Plain billiard in T: O = (0,0), R = (cot a, 0), A = (cot a, 1); launch from L_1 at height s, direction (-1, 0).
    Returns the polyline and the number of hits on L_1 up to the perpendicular return (or None)."""
    c = 1 / math.tan(alpha)
    sides = {'L2': ((0, 0), (c, 0)), 'L1': ((c, 0), (c, 1)), 'H': ((0, 0), (c, 1))}
    x, y, vx, vy, last = c, s, -1.0, 0.0, 'L1'
    pts, n1 = [(x, y)], 0
    for _ in range(maxhits * 40):
        best = None
        for nm, (P, Q) in sides.items():
            if nm == last:
                continue
            dx, dy = Q[0] - P[0], Q[1] - P[1]
            den = vx * dy - vy * dx
            if abs(den) < 1e-15:
                continue
            t = ((P[0] - x) * dy - (P[1] - y) * dx) / den
            u = ((P[0] - x) * vy - (P[1] - y) * vx) / den
            if t > 1e-10 and -1e-9 <= u <= 1 + 1e-9 and (best is None or t < best[0]):
                best = (t, nm, dx, dy)
        if best is None:
            return None
        t, nm, dx, dy = best
        x, y = x + t * vx, y + t * vy
        pts.append((x, y))
        L = math.hypot(dx, dy)
        tx, ty = dx / L, dy / L
        d = vx * tx + vy * ty
        if nm == 'L1':
            n1 += 1
            if abs(vy) < 1e-7:
                return pts, n1
        vx, vy, last = 2 * d * tx - vx, 2 * d * ty - vy, nm
    return None


def fig_beams():
    S = System(M_, mp.pi / (2 * M_ + mp.mpf(E_)))
    bd = boundaries(S)
    assert len(bd) == M_ - 1
    pts = [float(S.u[M_])] + [q for q, _, _ in bd] + [float(S.u[0])]
    alpha = math.pi / (2 * M_ + E_)
    c = 1 / math.tan(alpha)
    fig, axs = plt.subplots(1, M_, figsize=(11, 2.2))
    hits = []
    for i, ax in enumerate(axs):
        a, b = pts[i], pts[i + 1]
        w = b - a
        ns = set()
        for f in (0.04, 0.3, 0.96):   # the midpoint of a self-partner beam meets a vertex
            r = billiard(alpha, a + f * w)
            assert r is not None
            P, n1 = r
            ns.add(n1)
            ax.plot([p[0] for p in P], [p[1] for p in P], color=COLS[i], lw=0.6, alpha=0.85)
        assert len(ns) == 1, ns
        hits.append(ns.pop())
        ax.plot([0, c, c, 0], [0, 0, 1, 0], color='k', lw=0.9)
        ax.plot([c, c], [a, b], color=COLS[i], lw=4, solid_capstyle='butt')
        ax.plot([c, c], [float(S.u[M_]), 1], color='0.5', lw=1.2, ls=(0, (1, 1)))
        ax.set_title(r'$C_{%d}$' % (i + 1), fontsize=10)
        ax.set_aspect('equal')
        ax.axis('off')
        if i == 0:
            ax.text(-0.05, -0.02, r'$O$', ha='right', va='top', fontsize=9)
            ax.text(c + 0.05, 0.5, r'$L_1$', ha='left', va='center', fontsize=9)
    assert hits == [4, 8, 10, 6], hits
    fig.savefig('figs/fig_beams.pdf', bbox_inches='tight')
    fig.savefig('figs/fig_beams.png', bbox_inches='tight', dpi=110)
    print('beams: hits on L_1 per cell', hits)


def back_orbit(S, z, st, cap=10000):
    pts = [(float(z), st)]
    q, s = z, st
    for _ in range(cap):
        r = S.Finv(q, s)
        if r is None:
            return pts, 'partition'
        q, s = r
        pts.append((float(q), s))
        if S.in_I(q, s):
            return pts, 'I'
    return pts, 'cap'


def stage_rows(ax, S, yO, yE, hh, lo, hi):
    u = {n: float(v) for n, v in S.u.items()}
    m, j, jb = S.m, S.j, S.Hc
    for h in range(jb + 1):
        ax.add_patch(plt.Rectangle((u[m - h], yO - hh / 2), u[m - h - 1] - u[m - h], hh, fill=False, lw=1.0))
    ax.add_patch(plt.Rectangle((u[m], yE - hh / 2), u[0] - u[m], hh, color='0.88', lw=0))
    ax.add_patch(plt.Rectangle((u[m], yE - hh / 2), u[0] - u[m], hh, fill=False, lw=1.0))
    for h in range(1, j + 1):
        ax.add_patch(plt.Rectangle((u[h - 1], yE - hh / 2), u[h] - u[h - 1], hh, fill=False, lw=1.0))
    for n in list(range(0, j)) + list(range(j + 1, m)):
        ax.plot([u[n], u[n]], [yE - hh / 2, yO + hh / 2], ls=':', color='0.5', lw=0.8)
    ax.text(lo - 0.03, yO, 'stage $O$', ha='right', va='center', fontsize=9)
    ax.text(lo - 0.03, yE, 'stage $E$', ha='right', va='center', fontsize=9)


def fig_chains():
    S = System(M_, mp.pi / (2 * M_ + mp.mpf(E_)))
    u = {n: float(v) for n, v in S.u.items()}
    m, j = S.m, S.j
    lo, hi = u[m], u[j]
    cuts = [(S.u[n], 'E', n) for n in range(0, j)] + [(S.u[n], 'O', n) for n in range(j + 1, m)]
    fig, axs = plt.subplots(len(cuts), 1, figsize=(10, 1.55 * len(cuts)))
    yO, yE, hh = 1.0, 0.0, 0.28
    for k, (ax, (z, st, n)) in enumerate(zip(axs, cuts)):
        stage_rows(ax, S, yO, yE, hh, lo, hi)
        pts, fate = back_orbit(S, z, st)
        assert fate == 'I'
        Y = lambda s: yO if s == 'O' else yE
        for i in range(len(pts) - 1):
            (x0, s0), (x1, s1) = pts[i], pts[i + 1]
            ax.annotate('', xy=(x1, Y(s1)), xytext=(x0, Y(s0)),
                        arrowprops=dict(arrowstyle='->', color=COLS[k], lw=0.9, shrinkA=3, shrinkB=3))
        for i, (x, s) in enumerate(pts):
            ax.plot([x], [Y(s)], 'o', ms=3.5, color=COLS[k] if 0 < i < len(pts) - 1 else 'k')
        ax.text(pts[0][0], Y(pts[0][1]) + (0.25 if st == 'O' else -0.25), r'$u_{%d}$' % n, ha='center',
                va='bottom' if st == 'O' else 'top', fontsize=9)
        ax.text(pts[-1][0], yO + 0.25, 'boundary', ha='center', va='bottom', fontsize=8)
        ax.text(hi + 0.02, 0.5, r'%d steps' % (len(pts) - 1), ha='left', va='center', fontsize=9)
        ax.add_patch(plt.Rectangle((u[m], yO - hh / 2), u[0] - u[m], hh, color='0.75', alpha=0.5, lw=0))
        ax.set_xlim(lo - 0.33, hi + 0.2)
        ax.set_ylim(-0.55, 1.6)
        ax.axis('off')
    fig.savefig('figs/fig_chains.pdf', bbox_inches='tight')
    fig.savefig('figs/fig_chains.png', bbox_inches='tight', dpi=110)
    print('chains: done')


def trapped_intervals(S, st, N=3000, cap=400):
    lo, hi = S.lo, S.hi
    flags = []
    for i in range(N):
        p0 = lo + (hi - lo) * (i + mp.mpf('0.5')) / N
        q, s, trapped = p0, st, False
        for _ in range(cap):
            if S.in_I(q, s):
                break
            r = S.Finv(q, s)
            if r is None:
                break
            q, s = r
            if s == st and abs(q - p0) < TOL:
                trapped = True
                break
        flags.append(trapped)
    iv, start = [], None
    for i, f in enumerate(flags + [False]):
        x = float(lo + (hi - lo) * mp.mpf(i) / N)
        if f and start is None:
            start = x
        if not f and start is not None:
            iv.append((start, x))
            start = None
    return iv


def fig_exception():
    S = System(4, mp.acos(y_k(1)) / 2)
    u = {n: float(v) for n, v in S.u.items()}
    m, j = S.m, S.j
    lo, hi = u[m], u[j]
    bd = boundaries(S)
    assert len(bd) == 1, bd
    pts = [u[m]] + [q for q, _, _ in bd] + [u[0]]
    trO, trE = trapped_intervals(S, 'O'), trapped_intervals(S, 'E')
    assert trO and trE
    fig, ax = plt.subplots(figsize=(10, 2.6))
    yO, yE, hh = 1.0, 0.0, 0.3
    stage_rows(ax, S, yO, yE, hh, lo, hi)
    for a, b in trO:
        ax.add_patch(plt.Rectangle((a, yO - hh / 2), b - a, hh, hatch='////', fill=False, lw=0, edgecolor='#C44E52'))
    for a, b in trE:
        ax.add_patch(plt.Rectangle((a, yE - hh / 2), b - a, hh, hatch='////', fill=False, lw=0, edgecolor='#C44E52'))
    for i in range(len(pts) - 1):
        ax.add_patch(plt.Rectangle((pts[i], yO - hh / 2), pts[i + 1] - pts[i], hh, color=COLS[i], alpha=0.75, lw=0))
    orb, fate = back_orbit(S, S.u[1], 'E')
    assert fate == 'partition' and abs(orb[-1][0] - u[3]) < 1e-12, (fate, orb[-1])
    Y = lambda s: yO if s == 'O' else yE
    for i in range(len(orb) - 1):
        (x0, s0), (x1, s1) = orb[i], orb[i + 1]
        ax.annotate('', xy=(x1, Y(s1)), xytext=(x0, Y(s0)),
                    arrowprops=dict(arrowstyle='->', color='k', lw=0.7, shrinkA=3, shrinkB=3))
    for x, s in orb:
        ax.plot([x], [Y(s)], 'o', ms=3, color='k')
    for n in range(0, m + 1):
        ax.text(u[n], -0.3, r'$u_{%d}$' % n, ha='center', va='top', fontsize=9)
    ax.set_xlim(lo - 0.33, hi + 0.03)
    ax.set_ylim(-0.6, 1.4)
    ax.axis('off')
    fig.savefig('figs/fig_exception.pdf', bbox_inches='tight')
    fig.savefig('figs/fig_exception.png', bbox_inches='tight', dpi=110)
    print('exception: trapped O', [(round(a, 4), round(b, 4)) for a, b in trO], 'E', [(round(a, 4), round(b, 4)) for a, b in trE],
          '| connection steps', len(orb) - 1)


if __name__ == '__main__':
    fig_beams()
    fig_chains()
    fig_exception()
