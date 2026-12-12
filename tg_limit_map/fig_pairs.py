"""[Deposit] Figure 3 of II (fig_pairs.pdf): Lemma 3.3 at G = 3/68, j = 2, computed exactly, with its asserts (labels and images agree on a
grid, the disagreement strips exact, a wrong-shift control fires). Paper II: "The limit map of perpendicular beams in right
triangles II: rooms and the Aaronson--Keane walk". Research name: probes/s1101_fig_pairs.py, copied verbatim except imports
(deposit names), paths (data/ and figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through
run_all.py.

s1101 (T_G II referee B B17 (a)+(b), user option (a)): THE ROOM IDENTIFICATION of Lemma `lem:pairs` drawn, which is also the
series' first picture of T_G itself.  G = 3/68 (the point of Figs 1 and 3), room j = 2, G_j = 15/68, jG = 6/68.

Left: levels j, j + 1 of T_G in the shifted coordinate y~ (Pi_j(j, y) = (0, y + jG), Pi_j(j + 1, y) = (1, y - jG)).
Right: the first pair (levels 0, 1) of T_{G_j}.  On each level: the labels c~ of the step that stays in the pair (Z + G_j on the
lower level, Z on the upper), the level test (T_G: y~ = jG below, y~ = -jG above; T_{G_j}: y~ = 0), the half-lines where the step
leaves the pair (grey), and the strips where the two tests disagree (orange).  One orbit drawn in both panels: the state y~ = 27/68
on the lower level steps up with label 15/68 (same in both) to y~ = -3/68 on the upper level, where T_{G_j} steps down
(label 0, back to y~ = -3/68) and T_G leaves the room upward (y = y~ + jG = 3/68 > 0).

PRIOR ART: no earlier figure of T_G or of lem:pairs in the series (grep `includegraphics` in tex/tg1, tex/tgr, tex/tg1b).
ASSERTS (exact Fractions; each would fire if the figure were wrong):
  (a) Lemma pairs (i) on a grid of y~ (denominator 8q, both levels, |y~| < 2): when BOTH maps step inside the pair, the labels
      and the image agree (Pi_j T_G X = T_{G_j} Pi_j X); the directions differ EXACTLY on (0, jG] (lower) and (-jG, 0] (upper);
  (b) the drawn orbit: T_G and T_{G_j} as stated above;
  (c) CONTROL that fires: with the wrong shift (psi_j = +jG) the labels disagree somewhere on the grid.
Not a measurement; a figure only, no claim registered.
Usage: .venv/bin/python3.13 probes/s1101_fig_pairs.py -> probes/figs/s1101_pairs.{pdf,png} -> tex/tgr/fig_pairs.pdf
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import math, shutil
from fractions import Fraction as Fr

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.size'] = 9.5
matplotlib.rcParams['mathtext.fontset'] = 'stix'
matplotlib.rcParams['font.family'] = 'STIXGeneral'
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

INK, INK2 = '#0b0b0b', '#52514e'
BLUE_FILL, ORANGE_FILL, GREY_FILL = '#cde2fb', '#f6c3a9', '#e6e5e1'
H = Fr(1, 2)
G, J = Fr(3, 68), 2
GJ = (2 * J + 1) * G
q = G.denominator


def step(Gp, mu, y):
    """T_{Gp}: returns (mu', y', c) with c the label (sgn 0 := -1)."""
    mu2 = mu + (1 if y > 0 else -1)
    n = math.floor(y - mu2 * Gp + H)
    c = mu2 * Gp + n
    return mu2, y - 2 * c, c


def check(shift=-J * G):
    """Lemma pairs (i) on a grid; shift = psi_j."""
    bad_lab, dis = 0, {0: set(), 1: set()}
    for k in range(-16 * q, 16 * q):
        yt = Fr(2 * k + 1, 16 * q)                       # off the cut points (denominators divide 2q)
        for lvl in (0, 1):
            y = yt + shift if lvl == 0 else yt - shift    # Pi_j^{-1}
            m1, y1, _ = step(G, J + lvl, y)
            m2, y2, _ = step(GJ, lvl, yt)
            up1, up2 = m1 > J + lvl, m2 > lvl
            if up1 != up2:
                dis[lvl].add(yt)
                continue
            if lvl == 0 and up1 or lvl == 1 and not up1:   # both step inside the pair
                yt1 = y1 + shift if lvl == 0 else y1 - shift    # the image is on the OTHER level
                if (m1 - J, yt1) != (m2, y2):
                    bad_lab += 1
    return bad_lab, dis


def main():
    bad, dis = check()
    assert bad == 0, bad
    assert dis[0] and all(0 < t <= J * G for t in dis[0]) and dis[1] and all(-J * G < t <= 0 for t in dis[1])
    grid = [Fr(2 * k + 1, 16 * q) for k in range(-16 * q, 16 * q)]
    assert dis[0] == {t for t in grid if 0 < t <= J * G} and dis[1] == {t for t in grid if -J * G < t <= 0}
    badc, _ = check(shift=+J * G)
    assert badc > 0, 'control did not fire'
    # (b) the drawn orbit
    y0 = Fr(27, 68)
    m, y1, c = step(G, J, y0 - J * G)
    assert (m, y1 - J * G, c + J * G) == (J + 1, Fr(-3, 68), GJ)          # same step in shifted coordinates
    m2, yb, cb = step(GJ, 0, y0)
    assert (m2, yb, cb) == (1, Fr(-3, 68), GJ)
    assert step(GJ, 1, Fr(-3, 68))[:2] == (0, Fr(-3, 68))                   # T_{G_j}: down, label 0
    assert step(G, J + 1, Fr(-3, 68) + J * G)[0] == J + 2                   # T_G: leaves the room upward
    print(f'G = {G}, j = {J}, G_j = {GJ}: labels/images agree on the grid; disagreement strips exact '
          f'({len(dis[0])} + {len(dis[1])} grid states); control (wrong shift) fires on {badc}; drawn orbit OK')

    fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.5), gridspec_kw=dict(wspace=0.38))
    X0, X1 = -0.62, 0.62
    LOW, UP = 0.0, 1.0
    for ax, isT in zip(axes, (True, False)):
        thr_lo, thr_up = (J * G, -J * G) if isT else (Fr(0), Fr(0))
        for lvl, yl in ((0, LOW), (1, UP)):
            thr = thr_lo if lvl == 0 else thr_up
            # grey: the step leaves the pair (lower level: y~ <= thr goes down; upper: y~ > thr goes up)
            a, b = (X0, float(thr)) if lvl == 0 else (float(thr), X1)
            ax.add_patch(Rectangle((a, yl - 0.07), b - a, 0.14, fc=GREY_FILL, ec='none', zorder=1))
            if isT:                                        # the strip where the two tests disagree
                a, b = (0.0, float(J * G)) if lvl == 0 else (float(-J * G), 0.0)
                ax.add_patch(Rectangle((a, yl - 0.07), b - a, 0.14, fc=ORANGE_FILL, ec='none', zorder=2))
            ax.plot([X0, X1], [yl, yl], color=INK, lw=0.9, zorder=3)
            ax.plot([float(thr)] * 2, [yl - 0.13, yl + 0.13], color=INK, lw=0.9, ls=(0, (2, 1.5)), zorder=4)
            labs = [GJ + k for k in range(-2, 3)] if lvl == 0 else [Fr(k) for k in range(-2, 3)]
            for c in labs:
                if X0 <= c <= X1:
                    ax.plot([float(c)], [yl], marker='|', ms=9, mew=1.2, color=INK, zorder=5)
        # the drawn orbit
        ya, yb = Fr(27, 68), Fr(-3, 68)
        ax.annotate('', xy=(float(yb), UP - 0.05), xytext=(float(ya), LOW + 0.05),
                    arrowprops=dict(arrowstyle='-|>', mutation_scale=8, color=INK, lw=0.9, shrinkA=0, shrinkB=0), zorder=6)
        ax.plot([float(ya)], [LOW], 'o', ms=3, color=INK, zorder=7)
        ax.plot([float(yb)], [UP], 'o', ms=3, color=INK, zorder=7)
        if isT:
            ax.annotate('', xy=(float(yb), UP + 0.42), xytext=(float(yb), UP + 0.05),
                        arrowprops=dict(arrowstyle='-|>', mutation_scale=8, color=INK, lw=0.9, shrinkA=0, shrinkB=0), zorder=6)
            ax.text(float(yb) + 0.02, UP + 0.32, r'to level $j + 2$', ha='left', va='center', fontsize=7.5)
        else:
            ax.annotate('', xy=(float(yb) - 0.006, LOW + 0.05), xytext=(float(yb) - 0.006, UP - 0.05),
                        arrowprops=dict(arrowstyle='-|>', mutation_scale=8, color=INK, lw=0.9, shrinkA=0, shrinkB=0,
                                        ls=(0, (3, 2))), zorder=6)
        lv = (r'level $j + 1$', r'level $j$') if isT else (r'level $1$', r'level $0$')
        ax.text(X0 - 0.02, UP, lv[0], ha='right', va='center', fontsize=8)
        ax.text(X0 - 0.02, LOW, lv[1], ha='right', va='center', fontsize=8)
        ticks = [Fr(-1, 2), -J * G, Fr(0), J * G, GJ, Fr(1, 2)]
        ax.set_xticks([float(t) for t in ticks])
        ax.set_xticklabels([r'$-\frac{1}{2}$', r'$-jG$', '\n' + r'$0$', r'$jG$', r'$G_j$', r'$\frac{1}{2}$'], fontsize=7.5)
        ax.text(X1 + 0.03, -0.3, r'$\tilde y$', ha='left', va='center', fontsize=9)
        ax.set_xlim(X0 - 0.01, X1 + 0.01)
        ax.set_ylim(-0.35, 1.5)
        ax.set_yticks([])
        for sp in ('top', 'right', 'left'):
            ax.spines[sp].set_visible(False)
        ax.spines['bottom'].set_position(('data', -0.3))
        ax.set_title(r'(a) $T_G$ on levels $j$, $j + 1$, in $\tilde y$' if isT else r'(b) $T_{G_j}$ on levels $0$, $1$',
                     fontsize=9, loc='left')
    for ext in ('pdf', 'png'):
        fig.savefig('figs/fig_pairs.' + ext, dpi=200, bbox_inches='tight')
    print('wrote figs/fig_pairs.{pdf,png}')


if __name__ == '__main__':
    main()
