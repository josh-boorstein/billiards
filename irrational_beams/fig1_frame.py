"""[Deposit] Figure 1 (fig1.pdf): the polygon P, with the one-hit frame (R_3, t, n_3, psi) marked at the first hit. The same file is Figure 1 of the correspondence paper (fig_P.pdf there; since v1.10). Paper: "Irrational right
triangles with finitely many perpendicular beams". Research name: probes/s1082_fig1_frame.py, copied verbatim except imports
(figures.py is the research s987_beam2_figures.py), the output path (figs/fig1.pdf; no copy into the paper's source tree) and this
paragraph. Run through run_all.py.

s1082 — referee A R15(c) on the Theorem A note: Figure 1 (the polygon P) with the one-hit frame marked.

probes/s987_beam2_figures.py fig1 (panel m = 3, alpha = pi/6 - 0.035, the launch s = 0.7 (s987: 0.22) hitting S_3 then S_6), redrawn with
the same functions, plus, at the first hit (on S_3): the tangent point R_3 = r n_3, the offset t (the segment R_3 -> hit, along
tau_3), the outward normal n_3 and the incidence psi between n_3 and the direction of travel (dashed extension of the chord).
CONTROLS (asserted): the first hit is on S_3 and the second on S_6, perpendicular (as in s987); the drawn t equals the hit's
offset Y . tau_3 and 0 < psi < pi/2 with theta = phi_3 + psi.
Not pre-registered: a figure. PRIOR ART: probes/s987_beam2_figures.py fig1. DATA: none.
Output: probes/figs/s1082_fig1_frame.{pdf,png}, copied to tex/beamA/fig1.pdf.
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1082_fig1_frame.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import math
import shutil
from pathlib import Path

import numpy as np
import figures as B

plt = B.plt
ROOT = Path(__file__).resolve().parent.parent


def main():
    m = 3
    a = math.pi / (2 * m) - 0.035
    r = 1 / math.tan(a)
    fig, ax = plt.subplots(figsize=(5.2, 5.2))
    B.draw_P(ax, a, range(0, 2 * m + 1), side_labels=[(1, r'$S_1$', 0.32), (2, r'$S_2$', 0.32), (3, r'$S_3$', 0.32),
                                                      (4, r'$S_4$', 0.32), (5, r'$S_5$', 0.32), (6, r'$S_6$', -0.32)],
             faint=(2 * m,))
    ax.text(r + 0.14, -0.9, r'$S_0$', fontsize=9, ha='left', va='center')
    T0 = np.array([[0, 0], [r, 0], [r, 1]])
    ax.fill(T0[:, 0], T0[:, 1], color=B.FILL, zorder=0)
    ax.text(r * 0.82, 0.5, r'$T_0$', fontsize=9, ha='center')
    ax.text(r + 0.08, 0.5, r'$L_1$', fontsize=9, ha='left', va='center')
    ax.text(0.12, -0.17, r'$O$', fontsize=9)
    ax.text(r - 0.08, -0.13, r'$R_0$', fontsize=8, ha='right')
    ax.text(r + 0.06, 1.05, r'$A$', fontsize=8)
    s = 0.7
    hits = B.trace(a, s, m, maxhits=4, partial=True)
    assert [h[0] for h in hits][:3] == [0, 3, 6], [h[0] for h in hits]
    B.draw_traj(ax, hits, B.BLUE, lw=1.1)
    Y0, Y1 = hits[0][2], hits[1][2]
    u = (Y1 - Y0) / np.linalg.norm(Y1 - Y0)
    foot = Y0 - (Y0 @ u) * u
    ax.plot([0, foot[0]], [0, foot[1]], color=B.RED, lw=0.9, zorder=6)
    ax.text(foot[0] * 0.5 + 0.06, foot[1] * 0.5, r'$p$', color=B.RED, fontsize=10, ha='left', va='center')
    ax.plot([Y0[0]], [Y0[1]], 'o', color=B.BLUE, ms=3.5, zorder=6)
    ax.text(Y0[0] + 0.07, Y0[1], r'$s$', color=B.BLUE, fontsize=9, va='center')
    # the one-hit frame at the first hit, on S_3
    k, t, Y = hits[1]
    n, tau = B.nk(k, a), B.tk(k, a)
    Rk = r * n
    assert abs(Y @ tau - t) < 1e-12
    psi = math.atan2(u @ tau, u @ n)
    assert 0 < abs(psi) < math.pi / 2
    G = '#2a7f3f'
    ax.plot([Rk[0]], [Rk[1]], 'o', color=G, ms=3, zorder=7)
    ax.text(*(Rk - 0.2 * n - 0.06 * tau), r'$R_3$', fontsize=8, color=G, ha='center', va='center')
    off = 0.09 * n
    ax.plot([Rk[0] + off[0], Y[0] + off[0]], [Rk[1] + off[1], Y[1] + off[1]], color=G, lw=1.6, zorder=7)
    mid = (Rk + Y) / 2 + 0.24 * n
    ax.text(mid[0], mid[1], r'$t$', fontsize=10, color=G, ha='center', va='center')
    L = 0.9
    ax.plot([Y[0], Y[0] + L * n[0]], [Y[1], Y[1] + L * n[1]], color=G, lw=0.9, ls='--', zorder=7)
    ax.plot([Y[0], Y[0] + L * u[0]], [Y[1], Y[1] + L * u[1]], color=B.BLUE, lw=0.9, ls='--', zorder=7)
    ph_n, ph_u = math.atan2(n[1], n[0]), math.atan2(u[1], u[0])
    th = np.linspace(ph_n, ph_n + psi, 30)
    ax.plot(Y[0] + 0.75 * np.cos(th), Y[1] + 0.75 * np.sin(th), color=G, lw=0.9, zorder=7)
    tm = ph_n + psi / 2
    ax.text(Y[0] + 0.95 * math.cos(tm), Y[1] + 0.95 * math.sin(tm), r'$\psi$', fontsize=10, color=G, ha='center', va='center')
    ax.set_aspect('equal')
    lim = r + 0.95
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.axis('off')
    out = Path('figs') / 'fig1'
    for ext in ('pdf', 'png'):
        fig.savefig(f'{out}.{ext}', dpi=200, bbox_inches='tight')
    print('hit 1 on S_%d: t = %.4f, psi = %.4f' % (k, t, psi))


if __name__ == '__main__':
    main()
