"""[Deposit] Figure 1 of II (fig_rooms.pdf): the level against the step for one launch in each of the four cells at G = 3/68, with s_K marked;
cells computed exactly. Paper II: "The limit map of perpendicular beams in right triangles II: rooms and the Aaronson--Keane
walk". Research name: probes/s1091_figsA_rooms.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under
tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1091 (queue s1090-d, referee A R15 second half, T_G I (A)): fig:rooms with s_K MARKED — the s1089 figure (level mu_nu
against the hit nu for one launch in each of the four cells at the class point G = 3/68, scale K = 1, xi = 34/3 = [11; 3];
rooms shaded) with a separator at s_K = 2(K+1)(K+2)G = 9/17 between the cells that fold below level K + 2 and those that climb
to it (Theorem 2(iii) / Thm `thm:NFK` (i), (ii)).

Plot code: probes/s1089_tg1_figs.py fig_rooms (copied, not called: that function copies into tex/); cells from its exact
leg_cells (T_G is a translation on each lattice interval of width 2/q, one launch per interval, merged by itinerary).
ASSERTS (s1089's, plus the separator): the leg has K + (3 + a_1)/2 = 4 cells; the gluing cell starts at s_K and climbs to level
K + 2 and back, alternates 0, 1 in room 0, and retraces the climb; every cell ending at or below s_K has max level < K + 2
(Thm `thm:NFK` (i)) and every cell above s_K reaches level K + 2 and never K + 3.
Usage: python probes/s1091_figsA_rooms.py -> probes/figs/s1091_A_rooms.{pdf,png}   (NOT copied into tex/)
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
from fractions import Fraction as Fr

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.size'] = 9.5
matplotlib.rcParams['mathtext.fontset'] = 'stix'
matplotlib.rcParams['font.family'] = 'STIXGeneral'
import matplotlib.pyplot as plt

from fig_window import leg_cells, tex_fr, INK, INK2, BLUE_FILL, GREY_FILL


def main():
    G, K, a1 = Fr(3, 68), 1, 3
    assert 1 / (2 * G) == 11 + Fr(1, a1)
    sK = 2 * (K + 1) * (K + 2) * G
    assert sK == Fr(9, 17)
    cells = leg_cells(G)
    assert len(cells) == K + (3 + a1) // 2 == 4, cells
    glue = [c for c in cells if c[0] == sK]
    assert len(glue) == 1
    lv = glue[0][2]
    head = [min(n, 2 * K + 4 - n) for n in range(2 * K + 5)]
    assert lv[:2 * K + 5] == head, lv
    core = lv[2 * K + 4:len(lv) - 2 * K - 3]
    assert all(x == (i % 2) for i, x in enumerate(core)), core
    assert lv[-(2 * K + 3):] == lv[1:2 * K + 4][::-1]
    assert all(max(c[2]) < K + 2 for c in cells if c[1] <= sK)                       # thm:NFK (i)
    assert all(max(c[2]) == K + 2 for c in cells if c[0] >= sK)                      # climb to K + 2, not K + 3
    nlow = sum(1 for c in cells if c[1] <= sK)

    widths = [len(c[2]) + 1.5 for c in cells]
    fig, axes = plt.subplots(1, len(cells), figsize=(6.3, 2.35), sharey=True,
                             gridspec_kw=dict(width_ratios=widths, wspace=0.08))
    for ax, (lo, hi, lev) in zip(axes, cells):
        n = len(lev)
        for j in range(K + 2):
            ax.add_patch(plt.Rectangle((-0.75, j), n + 0.5, 1, fc=(BLUE_FILL if j % 2 == 0 else GREY_FILL), ec='none', zorder=0))
        ax.plot(range(n), lev, color=INK, lw=1.0, marker='o', ms=2.2, zorder=3)
        ax.set_title(r'$($' + tex_fr(lo) + r'$, $' + tex_fr(hi) + r'$)$', fontsize=9)
        ax.set_xlim(-0.75, n - 0.25)
        ax.set_xticks(range(0, n, 5) if n > 10 else range(0, n, 2 if n > 3 else 1))
        for sp in ('top', 'right'):
            ax.spines[sp].set_visible(False)
        if lo != cells[0][0]:
            ax.tick_params(axis='y', length=0)
    for j in range(K + 2):
        axes[-1].text(len(cells[-1][2]) + 0.2, j + 0.5, 'room %d' % j, va='center', ha='left', fontsize=8.5, color=INK2)
    axes[0].set_ylim(-0.15, K + 2.15)
    axes[0].set_yticks(range(K + 3))
    axes[0].set_ylabel(r'level $\mu_\nu$')
    fig.supxlabel(r'step $\nu$', fontsize=9.5, y=-0.06)
    # the separator at s_K, between the last cell below it and the gluing cell
    fig.canvas.draw()
    b0, b1 = axes[nlow - 1].get_position(), axes[nlow].get_position()
    xs = (b0.x1 + b1.x0) / 2
    fig.add_artist(plt.Line2D([xs, xs], [b0.y0 - 0.02, b0.y1 + 0.17], transform=fig.transFigure, color=INK, lw=0.8,
                              ls=(0, (3, 2))))
    fig.text(xs, b0.y1 + 0.19, r'$s_K = \frac{9}{17}$', ha='center', va='bottom', fontsize=9)
    fig.text(xs - 0.012, b0.y1 + 0.115, r'fold below level $K + 2$', ha='right', va='bottom', fontsize=8, color=INK2)
    fig.text(xs + 0.012, b0.y1 + 0.115, r'climb to level $K + 2$', ha='left', va='bottom', fontsize=8, color=INK2)
    for ext in ('pdf', 'png'):
        fig.savefig('figs/fig_rooms.' + ext, dpi=200, bbox_inches='tight')
    print(f'cells {[(str(c[0]), str(c[1]), len(c[2]) - 1, max(c[2])) for c in cells]}; s_K = {sK}; '
          f'wrote figs/fig_rooms.{{pdf,png}}')


if __name__ == '__main__':
    main()
