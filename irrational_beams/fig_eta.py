"""[Deposit] Figure 4 (fig_eta.pdf): the sequence eta_0, ..., eta_m of Lemma 4.4 at the root of (ST) with j = 5, m = 8. Paper: "Irrational
right triangles with finitely many perpendicular beams". Research name: probes/s1084_fig_eta.py, copied verbatim except the output
path (figs/fig_eta.pdf; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1084 — referee B11 (a): the Theorem A note's figure of the staircase sequence eta_0, ..., eta_m at a root of (ST).

At (j, m) = (5, 8), the exact root of eta_j = 0 in (pi/17, pi/16) (Brent, double precision): the points (k, eta_k), k = 0..m,
fall to eta_j = 0 and on to eta_m < 0 (Lemma lem:eta (b)-(d)); on the right, the fans I_i = (eta_i, eta_{i-1}), i = 1..j, as
intervals on the height axis, unfolded (2i - 1 <= m) or folded (2i - 1 > m). Asserted: eta_j = 0, strict decrease to j,
eta_l < 0 for j < l <= m, eta_m = sin(eps - alpha)/sin(alpha).
Not pre-registered: a figure. PRIOR ART: probes/s1081_fig_tiling.py (style, ST_ends). DATA: none.
Output: probes/figs/s1084_fig_eta.{pdf,png}, copied to tex/beamA/fig_eta.pdf.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import math
import shutil
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import brentq

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["mathtext.fontset"] = "cm"
BLUE, RED, INK, MUTED = '#2a78d6', '#c8553d', '#222222', '#8a8a85'
ROOT = Path(__file__).resolve().parent.parent
J, M = 5, 8


def eta(a, k, m):
    eps = math.pi - 2 * m * a
    return 1 - 2 / math.sin(a) ** 2 * (math.sin(k * a) ** 2 - math.cos(a) * math.sin(k * a) * math.sin(eps + (k - 1) * a))


def main():
    a = brentq(lambda a: eta(a, J, M), math.pi / (2 * M + 1) * (1 + 1e-12), math.pi / (2 * M) * (1 - 1e-12), xtol=1e-15)
    eps = math.pi - 2 * M * a
    e = [eta(a, k, M) for k in range(M + 1)]
    assert abs(e[J]) < 1e-10 and all(e[k] > e[k + 1] for k in range(J))
    assert all(e[l] < 0 for l in range(J + 1, M + 1))
    assert abs(e[M] - math.sin(eps - a) / math.sin(a)) < 1e-12
    assert e[M - 1] < e[M]                     # the turn is visible at this (j, m)

    fig, ax = plt.subplots(figsize=(5.2, 3.0))
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.axhline(1, color=MUTED, lw=0.8, ls=':')
    ax.plot(range(M + 1), e, color=INK, lw=0.9, zorder=2)
    ax.scatter(range(J + 1), e[:J + 1], color=INK, s=18, zorder=3)
    ax.scatter(range(J + 1, M + 1), e[J + 1:], facecolors='white', edgecolors=INK, s=18, zorder=3)
    for k in range(M + 1):
        ax.annotate(rf'$\eta_{k}$', (k, e[k]), textcoords='offset points', xytext=(5, 4), fontsize=8, color=INK)
    x0 = M + 0.9
    for i in range(1, J + 1):
        folded = 2 * i - 1 > M
        col = RED if folded else BLUE
        ax.plot([x0, x0], [e[i] + 0.006, e[i - 1] - 0.006], color=col, lw=4, solid_capstyle='butt')
        ax.text(x0 + 0.18, (e[i] + e[i - 1]) / 2, rf'$I_{i}$', va='center', fontsize=8, color=col)
    ax.set_xlim(-0.4, M + 1.6)
    ax.set_xticks(range(M + 1))
    ax.set_xlabel(r'$k$')
    ax.set_ylabel(r'height $s$')
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    out = Path('figs')
    fig.savefig(out / 'fig_eta.pdf')
    fig.savefig(out / 'fig_eta.png', dpi=150)
    print('alpha/pi =', a / math.pi, 'eta =', [round(v, 4) for v in e])


if __name__ == '__main__':
    main()
