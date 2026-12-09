"""[Deposit] Figure 2 (fig_tiling.pdf): a finite partition as a tiling of the leg, one column per family. Paper: "Irrational right triangles
with finitely many perpendicular beams". Research name: probes/s1081_fig_tiling.py, copied verbatim except the output path
(figs/fig_tiling.pdf under irrational_beams/; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1081 — referee B21 (a): the Theorem A note's figure of a finite partition as a tiling of the leg L1.

Three columns, one per family, each at an exact root (Brent on the defining equation, double precision):
  (F)  J = 3, m = 3:  fans (b_{i-1}, b_i), b_i = 2 cot(a) sum_{l<=i} sin(l eps); junctions b_1, b_2 are O-grazes;
                      the top end b_3 = 1 is the A-O coincidence (the O-graze reaches A).
  (ST) j = 3, m = 5:  fans (eta_i, eta_{i-1}); junctions eta_1, eta_2 are A-grazes (t_{2i} = 1); the bottom end eta_3 = 0
                      is the A-O coincidence (the A-graze reaches s = 0, whose trajectory runs into O).
  (W)  m = 4:         fans (0, B - 1) and (B - 1, 1), B = 2 cot(a) sin(eps); the junction B - 1 is the A-O coincidence.
Each fan is drawn as its two beams, split at its centre (the midpoint of its ends, by the reversal identities of the note's
proofs: F c_i = b_{i-1} + b_i, ST c_i = eta_{i-1} + eta_i, W c = B and c = s* = B - 1). Asserted: the defining equation holds
at the root and the ends are ordered.
Not pre-registered: a figure. PRIOR ART: probes/s987_beam2_figures.py (style, F_root/ST_root). DATA: none.
Output: probes/figs/s1081_fig_tiling.{pdf,png}, copied to tex/beamA/fig_tiling.pdf.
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
BLUE, RED, INK, MUTED, FILL2 = '#2a78d6', '#c8553d', '#222222', '#8a8a85', '#cfe0f5'
ROOT = Path(__file__).resolve().parent.parent


def F_ends(m, J):
    def f(a):
        return (-1) ** J * math.cos(a) * math.sin((2 * J + 1) * m * a) - math.sin((m - 1) * a)
    eps_star = math.pi / (2 * m * J + 1)
    a = brentq(f, (math.pi - eps_star) / (2 * m) * (1 + 1e-12), math.pi / (2 * m) * (1 - 1e-12))
    eps = math.pi - 2 * m * a
    b = [2 / math.tan(a) * sum(math.sin(l * eps) for l in range(1, i + 1)) for i in range(J + 1)]
    assert abs(b[J] - 1) < 1e-9
    return a, b


def ST_ends(m, j):
    def eta(a, k):
        eps = math.pi - 2 * m * a
        return 1 - 2 / math.sin(a) ** 2 * (math.sin(k * a) ** 2 - math.cos(a) * math.sin(k * a) * math.sin(eps + (k - 1) * a))
    a = brentq(lambda a: eta(a, j), math.pi / (2 * m + 1) * (1 + 1e-12), math.pi / (2 * m) * (1 - 1e-12))
    e = [eta(a, k) for k in range(j + 1)]
    assert abs(e[j]) < 1e-9 and all(e[k] > e[k + 1] for k in range(j))
    return a, sorted(e)


def W_ends(m):
    def W(a):
        return (math.sin((2 * m + 1) * a) + 3 * math.sin((2 * m - 1) * a) + 2 * math.sin((2 * m - 3) * a)
                - 2 * math.sin(a) - 3 * math.sin(3 * a))
    a = brentq(W, math.pi / (2 * m + 1) * (1 + 1e-12), math.pi / (2 * m) * (1 - 1e-12))
    B = 2 / math.tan(a) * math.sin(math.pi - 2 * m * a)
    assert 1 < B < 2
    return a, [0.0, B - 1, 1.0]


def column(ax, x, ends, kinds, title, sub):
    """ends: bottom-to-top fan ends; kinds[k]: label of the junction at ends[k] ('A', 'O', 'AO', '')."""
    ax.plot([x, x], [0, 1], color=INK, lw=1.0, zorder=1)
    for k in range(len(ends) - 1):
        lo, hi = ends[k], ends[k + 1]
        c2 = (lo + hi) / 2
        for y0, y1, col in ((lo, c2, BLUE), (c2, hi, FILL2)):
            ax.add_patch(plt.Rectangle((x - 0.07, y0), 0.14, y1 - y0, facecolor=col, edgecolor='white', lw=0.8, zorder=2))
        ax.plot([x - 0.1, x + 0.1], [c2, c2], color=MUTED, lw=0.6, ls=':', zorder=3)
        ax.plot([x], [c2], marker='o', ms=2.6, color=INK, zorder=4)
    for y, kd in zip(ends, kinds):
        if not kd:
            continue
        if kd == 'AO':
            ax.plot([x - 0.13, x + 0.13], [y, y], color=RED, lw=2.2, zorder=5)
            ax.text(x + 0.17, y, r'$A$–$O$', color=RED, fontsize=9, va='center')
        else:
            ax.plot([x - 0.11, x + 0.11], [y, y], color=INK, lw=1.2, zorder=5)
            ax.text(x + 0.17, y, rf'${kd}$', color=INK, fontsize=9, va='center')
    ax.text(x, -0.09, title, ha='center', fontsize=10)
    ax.text(x, -0.15, sub, ha='center', fontsize=8, color=MUTED)


def main():
    aF, bF = F_ends(3, 3)
    aS, eS = ST_ends(5, 3)
    aW, eW = W_ends(4)
    fig, ax = plt.subplots(figsize=(6.4, 4.3))
    column(ax, 0.0, bF, ['', 'O', 'O', 'AO'], r'(F), $J = 3$', r'$m = 3$')
    column(ax, 1.0, eS, ['AO', 'A', 'A', ''], r'(ST), $j = 3$', r'$m = 5$')
    column(ax, 2.0, eW, ['', 'AO', ''], r'Prop. W', r'$m = 4$')
    ax.text(-0.55, 0, r'$0$', fontsize=9, va='center')
    ax.text(-0.55, 1, r'$1$', fontsize=9, va='center')
    ax.text(-0.55, 0.5, r'$L_1$', fontsize=10, va='center')
    ax.set_xlim(-0.65, 2.55)
    ax.set_ylim(-0.19, 1.03)
    ax.axis('off')
    out = Path('figs') / 'fig_tiling'
    for ext in ('pdf', 'png'):
        fig.savefig(f'{out}.{ext}', dpi=200, bbox_inches='tight')
    print('F  alpha/pi', round(aF / math.pi, 8), 'ends', [round(v, 4) for v in bF])
    print('ST alpha/pi', round(aS / math.pi, 8), 'ends', [round(v, 4) for v in eS])
    print('W  alpha/pi', round(aW / math.pi, 8), 'ends', [round(v, 4) for v in eW])


if __name__ == '__main__':
    main()
