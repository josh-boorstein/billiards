"""[Deposit] Figure 3 (fig_zigzag.pdf): the top fan of Theorem A(F), J = 3, m = 3, in P. Paper: "Irrational right triangles with finitely many
perpendicular beams". Research name: probes/s1081_fig_zigzag.py, copied verbatim except imports (figures.py is the research
s987_beam2_figures.py), the output path (figs/fig_zigzag.pdf; no copy into the paper's source tree) and this paragraph. Run
through run_all.py.

s1081 — referee B21 (b): the Theorem A note's figure of the (F) zigzag in P (Section 4.1, "Geometrically, the trajectory
zigzags ...").

Panel (b) of probes/s987_beam2_figures.py's fig2, drawn alone with that module's own functions (draw_P, trace, F_root): the
root of (F) at J = 3, m = 3, the top fan (b_2, b_3 = 1), seven launches across it and one highlighted at s = 0.8, hits numbered.
CONTROLS (asserted, as in s987): every launch in the fan hits S_3, S_0, S_3, S_6, S_3, S_6 (steps m, -m, m, m, -m, m from S_0:
out three, back three, the last perpendicular) and returns at height b_2 + b_3 - s; b_3 = 1 at the root.
Not pre-registered: a figure. PRIOR ART: probes/s987_beam2_figures.py fig2 (b). DATA: none.
Output: probes/figs/s1081_fig_zigzag.{pdf,png}, copied to tex/beamA/fig_zigzag.pdf.
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1081_fig_zigzag.py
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
    J, i, m = 3, 3, 3
    a = B.F_root(m, J)
    r = 1 / math.tan(a)
    d = math.pi / (2 * m) - a
    b = [2 * r * sum(math.sin(2 * m * l * d) for l in range(1, k + 1)) for k in range(J + 1)]
    assert abs(b[J] - 1) < 1e-9
    fig, bx = plt.subplots(figsize=(4.6, 4.6))
    B.draw_P(bx, a, range(-1, 2 * m + 1), sectors=False, faint=(2 * m,),
             side_labels=[(0, r'$S_0$', 0.32), (3, r'$S_3$', 0.42), (6, r'$S_6$', -0.3)])
    c = (b[i - 1] + b[i]) / 2
    for s_ in np.linspace(b[i - 1], b[i], 9)[1:-1]:
        hits = B.trace(a, s_, m)
        assert [h[0] for h in hits] == [0, 3, 0, 3, 6, 3, 6], [h[0] for h in hits]
        assert abs(abs(hits[-1][1]) - (2 * c - s_)) < 1e-9
        if abs(s_ - 0.8) > 0.07:
            B.draw_traj(bx, hits, B.BLUE, lw=0.6, alpha=0.25)
    hits = B.trace(a, 0.8, m)
    B.draw_traj(bx, hits, B.BLUE, lw=1.3)
    for q, (_, _, Y) in enumerate(hits[1:], start=1):
        off = 0.16 if Y[0] > 0 else -0.16
        bx.text(Y[0] + off, Y[1], rf'${q}$', fontsize=8, color=B.BLUE, ha='center', va='center')
    bx.plot([r, r], [b[i - 1], b[i]], color=B.RED, lw=3, solid_capstyle='butt', zorder=6)
    bx.text(r + 0.32, c + 0.12, 'fan', color=B.RED, fontsize=9, va='center')
    bx.set_aspect('equal')
    lim = r + 0.6
    bx.set_xlim(-lim, lim)
    bx.set_ylim(-lim, lim)
    bx.axis('off')
    out = Path('figs') / 'fig_zigzag'
    for ext in ('pdf', 'png'):
        fig.savefig(f'{out}.{ext}', dpi=200, bbox_inches='tight')
    print('alpha/pi', round(a / math.pi, 8), 'fan', (round(b[i - 1], 4), round(b[i], 4)))


if __name__ == '__main__':
    main()
