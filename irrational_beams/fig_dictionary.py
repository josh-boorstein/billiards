"""[Deposit] Figure 2 (fig_dictionary.pdf): the dictionary of Proposition 3.4 on one trajectory (Theorem A(ST), j = 2, m = 4, launch s = 0.3;
the T_G orbit at G = 3/8). Paper: "Non-degenerate finite points of a limit map lift to irrational right triangles with finitely
many perpendicular beams" (in preparation). Research name: probes/s1103_fig_dictionary.py, copied verbatim except imports (deposit
names), the output path (figs/ under irrational_beams/; no copy into the paper's source tree) and this paragraph. Run through
run_all.py.

s1103 — beamcorr referee B21 (c): one trajectory in P beside its T_G orbit (the dictionary, Prop. prop:K / Table tab:dict).

A figure, not a measurement.  Left: Theorem A(ST) with j = 2 at m = 4 (the root of (ST), G(m) near G* = 3/8), the trajectory from
the launch s = 0.3 in the bottom fan, hits numbered — steps (m, m-1, m-2, m-2, m-1, m), the last perpendicular.  Right: the T_G
orbit of (0, s/2) at G = 3/8 (filled), up to its first visit to the fold, beside the billiard's own (mu_nu, (-1)^nu p_nu / 2) at
m = 4 (open), mu_nu read off T_G; the fold drawn as the two segments {mu = -1, 0 < y < 1/2} and {mu = 1, -1/2 <= y < 0}.
CONTROLS (asserted): the billiard's side indices are 0, 4, 7, 9, 11, 14, 18 (on the cover; all steps positive),
read as offsets delta = (0, -1, -2, -2, -1, 0); T_G's itinerary gives the same offsets through delta_{nu+1} = -sgn y_nu (n_nu -
n_{nu-1}); the orbit reaches the fold at step ell - 1 with ell = 6 hits; |(-1)^nu p_nu/2 - y_nu| = O(alpha^2) (printed).
Not pre-registered: a figure.  PRIOR ART: probes/s987_beam2_figures.py (trace, draw_P, tg_orbit, ST_root); fig3 there draws the two
(ST) fans in P.  DATA: none.
Output: tex/beamcorr/fig_dictionary.pdf (copy in probes/figs/).
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1103_fig_dictionary.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import math
import shutil
from pathlib import Path

import numpy as np
import figures as B

plt = B.plt
ROOT = Path(__file__).resolve().parent.parent


def tg_itinerary(G, s, nmax=40):
    """T_G orbit of (0, s/2) up to the fold: lists of (mu, y, n) for nu = 0..ell-1 (n_nu is the n of the step from nu)."""
    mu, y = 0, s / 2
    out = []
    for _ in range(nmax):
        g = 1 if y > 0 else -1
        mu2 = mu + g
        n = math.floor(y - mu2 * G + 0.5)
        out.append((mu, y, n))
        if mu2 == -mu - g and n == 0:
            return out
        mu, y = mu2, y - 2 * mu2 * G - 2 * n
    raise RuntimeError('no fold')


def main():
    m, j, s = 4, 2, 0.3
    Gs = 3 / 8
    a = B.ST_root(m, j)
    r = 1 / math.tan(a)
    hits = B.trace(a, s, m)
    ks = [h[0] for h in hits]
    steps = [k2 - k1 for k1, k2 in zip(ks, ks[1:])]
    delta_P = [abs(D) - m for D in steps]
    assert delta_P == [0, -1, -2, -2, -1, 0], (ks, delta_P)
    # moments after each hit: p_nu = X x d along the chord leaving hit nu
    pts = [h[2] for h in hits]
    p = [s]
    for X, Y in zip(pts[1:-1], pts[2:]):
        d = (Y - X) / np.linalg.norm(Y - X)
        p.append(X[0] * d[1] - X[1] * d[0])
    orb = tg_itinerary(Gs, s)
    ell = len(orb)
    assert ell == len(steps) == 6, (ell, len(steps))
    ns = [o[2] for o in orb]
    delta_T = [0] + [-(1 if orb[nu][1] > 0 else -1) * (ns[nu] - ns[nu - 1]) for nu in range(1, ell)]
    assert delta_T == delta_P, (delta_T, delta_P)
    yP = [(-1) ** nu * p[nu] / 2 for nu in range(ell)]
    dev = max(abs(yP[nu] - orb[nu][1]) for nu in range(ell))

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 3.3), gridspec_kw=dict(width_ratios=[1, 1.05], wspace=0.25))
    B.draw_P(ax, a, range(-1, 2 * m + 1), sectors=False, faint=(2 * m,), side_labels=[(0, r'$S_0$', 0.35)])
    B.draw_traj(ax, hits, B.BLUE, lw=1.2)
    pos = []
    for q, (_, _, Y) in enumerate(hits[1:], start=1):
        R = Y / np.linalg.norm(Y)
        pos.append([q, Y - 0.22 * R, np.array([-R[1], R[0]])])
    # s1112 (referee B B28 (b)): labels of hits landing close together (near S_0) pushed apart along the boundary, and off s
    for i in range(len(pos)):
        for j in range(i + 1, len(pos)):
            if np.linalg.norm(pos[i][1] - pos[j][1]) < 0.5:
                pos[i][1] = pos[i][1] + 0.36 * pos[i][2]
                pos[j][1] = pos[j][1] - 0.36 * pos[j][2]
    for q, P_, _ in pos:
        ax.text(*P_, rf'${q}$', fontsize=8, color=B.BLUE, ha='center', va='center')
    ax.plot([r], [s], 'o', color=B.RED, ms=4, zorder=7)
    ax.text(r + 0.15, s, r'$s$', color=B.RED, fontsize=9, va='center')
    lim = r + 0.55
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_title(r'(a) in $P$, $m = 4$', fontsize=9)

    for mu0, y0, y1 in ((-1, 0.0, 0.5), (1, -0.5, 0.0)):
        bx.plot([mu0, mu0], [y0, y1], color=B.RED, lw=4, alpha=0.35, solid_capstyle='butt', zorder=1)
    bx.text(-1.12, 0.25, 'fold', color=B.RED, fontsize=8, ha='right', va='center')
    mus = [o[0] for o in orb]
    ys = [o[1] for o in orb]
    bx.plot(mus, ys, color=B.INK, lw=0.8, zorder=2)
    bx.scatter(mus, ys, s=22, color=B.INK, zorder=3, label=r'$T_G$ orbit, $G = 3/8$')
    bx.scatter(mus, yP, s=34, facecolors='none', edgecolors=B.BLUE, linewidths=1.0, zorder=4,
               label=r'$(\mu_\nu, (-1)^\nu p_\nu/2)$ in $P$, $m = 4$')
    for nu, (x_, y_) in enumerate(zip(mus, ys)):
        bx.text(x_ + 0.13, y_ + 0.03, rf'${nu}$', fontsize=8, color=B.INK, va='bottom')
    bx.axhline(0, color=B.FAINT, lw=0.6, zorder=0)
    bx.set_xlabel(r'level $\mu$', fontsize=9)
    bx.set_ylabel(r'position $y$', fontsize=9)
    bx.set_xticks(range(min(mus) - 1, max(mus) + 2))
    bx.tick_params(labelsize=8)
    for sp_ in ('top', 'right'):
        bx.spines[sp_].set_visible(False)
    bx.legend(fontsize=7.5, frameon=False, loc='upper right', bbox_to_anchor=(1.08, 1.0))
    bx.set_title(r'(b) the $T_G$ orbit of $(0, s/2)$', fontsize=9)

    out = Path('figs') / 'fig_dictionary'
    for ext in ('pdf', 'png'):
        fig.savefig(f'{out}.{ext}', dpi=200, bbox_inches='tight')
    print(dict(alpha_over_pi=round(a / math.pi, 6), G_m=round(math.pi / (2 * a) - m, 4), ks=ks, delta=delta_P,
               mus=mus, ys=[round(v, 4) for v in ys], yP=[round(v, 4) for v in yP], max_dev=round(dev, 4)))


if __name__ == '__main__':
    main()
