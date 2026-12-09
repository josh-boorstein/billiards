"""[Deposit] Figure 5 (fig_staircase.pdf): the middle fan of Theorem A(ST), j = 3, m = 5, in P. Paper: "Irrational right triangles with
finitely many perpendicular beams". Research name: probes/s1082_fig_staircase.py, copied verbatim except imports (figures.py is
the research s987_beam2_figures.py), the output path (figs/fig_staircase.pdf; no copy into the paper's source tree) and this
paragraph. Run through run_all.py.

s1082 — referee A R5/R15(a) on the Theorem A note: the figure of one (ST) fan in P (Section 4.2, the Idea paragraph).

Drawn with probes/s987_beam2_figures.py's functions (draw_P, trace, ST_root), as probes/s1081_fig_zigzag.py: the root of (ST)
at (j, m), the fan I_i = (eta_i, eta_{i-1}), launches across it, one highlighted with its hits numbered.
CONTROLS (asserted): every launch in I_i follows the step sequence D_i = (m, m-1, ..., m-2i+2, m-2i+2, ..., m) (|k_nu - k_{nu-1}|),
returns perpendicularly at height eta_{i-1} + eta_i - s (Lemma 3.3: c_i = eta_{i-1} + eta_i), and eta_j = 0 at the root; a launch
just above eta_{i-1} follows D_{i-1} instead (i >= 2).
Not pre-registered: a figure. PRIOR ART: probes/s1081_fig_zigzag.py (the (F) panel). DATA: none.
Output: probes/figs/s1082_fig_staircase.{pdf,png}, copied to tex/beamA/fig_staircase.pdf.
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1082_fig_staircase.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import math
import shutil
from pathlib import Path

import numpy as np
import figures as B

plt = B.plt
ROOT = Path(__file__).resolve().parent.parent


def eta(k, a, m):
    e = math.pi - 2 * m * a
    return 1 - 2 / math.sin(a) ** 2 * (math.sin(k * a) ** 2 - math.cos(a) * math.sin(k * a) * math.sin(e + (k - 1) * a))


def steps(hits):
    ks = [h[0] for h in hits]
    return [abs(ks[n] - ks[n - 1]) for n in range(1, len(ks))]


def main(j=3, m=5, i=2, s_hi=None, tag=''):
    a = B.ST_root(m, j)
    r = 1 / math.tan(a)
    E = [eta(k, a, m) for k in range(j + 1)]
    assert abs(E[j]) < 1e-9 and all(E[k] > E[k + 1] for k in range(j))
    lo, hi = E[i], E[i - 1]
    s_hi = (lo + hi) / 2 + 0.3 * (hi - lo) if s_hi is None else s_hi
    Dl = lambda i_: list(range(m, m - 2 * i_ + 1, -1)) + list(range(m - 2 * i_ + 2, m + 1))
    D = Dl(i)
    fig, bx = plt.subplots(figsize=(4.8, 4.8))
    ks = set()
    for s_ in np.linspace(lo, hi, 11)[1:-1]:
        hits = B.trace(a, s_, m)
        assert steps(hits) == D, (s_, steps(hits))
        assert abs(abs(hits[-1][1]) - (hi + lo - s_)) < 1e-9
        ks |= {h[0] for h in hits}
        if abs(s_ - s_hi) > 0.04 * (hi - lo):
            B.draw_traj(bx, hits, B.BLUE, lw=0.6, alpha=0.25)
    if i >= 2:
        assert steps(B.trace(a, hi + 1e-3, m)) == Dl(i - 1)
    hits = B.trace(a, s_hi, m)
    assert steps(hits) == D
    B.draw_P(bx, a, sorted(ks), sectors=False,
             side_labels=[(k, rf'$S_{{{k}}}$' if k >= 0 else rf'$S_{{-{-k}}}$', 0.28) for k in sorted(ks)])
    B.draw_traj(bx, hits, B.BLUE, lw=1.3)
    for q, (_, _, Y) in enumerate(hits[1:], start=1):
        R = Y / np.linalg.norm(Y) * (np.linalg.norm(Y) - 0.17)
        bx.text(R[0], R[1], rf'${q}$', fontsize=7.5, color=B.BLUE, ha='center', va='center')
    bx.plot([r, r], [lo, hi], color=B.RED, lw=3, solid_capstyle='butt', zorder=6)
    bx.text(r + 0.12, (lo + hi) / 2, 'fan', color=B.RED, fontsize=9, va='center', ha='left')
    bx.set_aspect('equal')
    lim = r + 0.5
    bx.set_xlim(-lim, lim)
    bx.set_ylim(-lim, lim)
    bx.axis('off')
    out = Path('figs') / f'fig_staircase{tag}'
    for ext in ('pdf', 'png'):
        fig.savefig(f'{out}.{ext}', dpi=200, bbox_inches='tight')
    print('alpha/pi', round(a / math.pi, 8), 'eta', [round(x, 4) for x in E], 'sides', [h[0] for h in hits], 'steps', D)


if __name__ == '__main__':
    import sys
    if len(sys.argv) > 1:
        j_, m_, i_ = map(int, sys.argv[1:4])
        main(j_, m_, i_, tag=f'_{j_}_{m_}_{i_}')
    else:
        main()
