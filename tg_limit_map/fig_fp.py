"""[Deposit] Figure 2 of I (fig_fp.pdf): the leg near G* = 7/40 for |G - G*| <= eta = 1/2960, drawn exactly, with its asserts (cells,
tight-line slopes, kinks 20 and 40, chi = 3, uncovered length, the alternation). Paper I: "The limit map of perpendicular beams in
right triangles I: the integer atlas and the finite points". Research name: probes/s1091_figsA_fp.py, copied verbatim except
imports (deposit names), paths (data/ and figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run
through run_all.py.

s1091 (queue s1090-d, referee A R15 first half, T_G I (A)): REDRAW of fig:fp, the leg near the finite point G* = 7/40,
drawn EXACTLY from the cells' constraint lines, now with EVERY tight line through every junction dashed across the window and
labelled with its slope, so the wedge of Theorem `thm:alt` (Thm 5.1) is visible, and with a broken axis that shows the lowest
cell (0, 7/10) down to the box line s = 0.

OBJECT. As probes/s1075_fig_finite_point.py (the s1075 version, kept): the cells of G* = 7/40 are sections of atlas polygons
(Prop. 0(iii), Lemma `lem:atlas`); for 0 < |G - G*| <= eta = 1/(q A_*) (Cor. `cor:geom`(iii)) the sections are the intervals
between the highest line tight at the lower end and the lowest line tight at the upper end. The horizontal axis is now e = 2G
(the atlas coordinate of Lemma `lem:atlas`), so the drawn slopes ARE the labelled slopes A of s = A e + C.
Source definitions: Lo_j / Up_j / kink kappa_i (Section `sec:finitegeom`, before Thm `thm:alt`); Thm `thm:alt` (i) (the minimal
slopes of Lo_j and Up_j agree), (ii) (rates kappa_{j+1} right, kappa_j left); Cor. `cor:geom` (iii) (uncovered = 2|dG| sum kappa).

ASSERTS (each would fire if the figure were wrong):
  (a) G* is finite (cells_at status) with the four cells (0, 7/10), (7/10, 4/5), (4/5, 9/10), (9/10, 1), closing hits 2, 18, 22, 26;
  (b) the s1075 asserts: sum(kappa) = (q/2) chi with chi odd; at +-eta the sections are nonempty, ordered, and leave exactly
      2 eta sum(kappa) uncovered; gap sides alternate + - + - from the bottom;
  (c) Thm `thm:alt` (i) at every junction: min slope of Lo_j = min slope of Up_j, attained by one line; every other line steeper;
  (d) the drawn lines are ALL tight lines at each junction (union of Lo_j and Up_j, box lines included) and their slopes are the
      caption's (2, 22), (28, 48), (34, 74), (0, 40); the bottom junction s = 0 carries the box line only (no gap there);
  (e) the wedge at each junction, measured on the drawn lines at e* +- 2 eta, equals the rate of Thm `thm:alt` (ii) times 2 eta.
Not a measurement; a figure only, no claim registered.
Usage: python probes/s1091_figsA_fp.py -> probes/figs/s1091_A_fp.{pdf,png}   (NOT copied into tex/)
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

from finite_atlas import cells_at, tight_lines

INK, INK2 = '#0b0b0b', '#52514e'
BLUE_FILL, BLUE2, ORANGE_FILL = '#cde2fb', '#a9cbf3', '#f6c3a9'
GSTAR = Fr(7, 40)
S_TOP_LO = Fr(133, 200)        # main panel s in [0.665, 1]
S_BOT_HI = Fr(3, 100)          # bottom strip s in [0, 0.03]
BOX0, BOX1 = (Fr(0), Fr(0)), (Fr(0), Fr(1))
LABEL_AT = [(0.25, 0.682), (-0.97, 0.742), (-0.97, 0.822), (-0.97, 0.925)]   # cell labels, clear of the dashed lines


def section(cell, e):
    lo, hi = Fr(-10**9), Fr(10**9)
    for (a, b, c), _ in cell['cons']:
        v = -(a * e + c) / b
        lo, hi = (max(lo, v), hi) if b > 0 else (lo, min(hi, v))
    return lo, hi


def tex_fr(x):
    return '$%d$' % x if x.denominator == 1 else r'$\frac{%d}{%d}$' % (x.numerator, x.denominator)


def main():
    G = GSTAR
    q = G.denominator
    es = 2 * G
    cells, st = cells_at(G, 4000)
    assert st == 'finite', st
    cells.sort(key=lambda c: c['lo'])
    assert [(c['lo'], c['hi'], c['ell']) for c in cells] == [(Fr(0), Fr(7, 10), 2), (Fr(7, 10), Fr(4, 5), 18),
                                                             (Fr(4, 5), Fr(9, 10), 22), (Fr(9, 10), Fr(1), 26)]   # (a)
    N = len(cells)
    Astar = max(Fr(-a, b) for c in cells for (a, b, _), _t in c['cons'])
    eta = Fr(1, q * Astar)
    kap = []
    for c in cells:
        sl = [L[0] for L in tight_lines(c, es, c['lo'], upper=False)]
        kap.append(max(sl) - min(sl))
    chi = sum(kap) / (q // 2)
    assert chi.denominator == 1 and chi % 2 == 1                                                               # (b)
    for sg in (1, -1):
        secs = [section(c, 2 * (G + sg * eta)) for c in cells]
        assert all(l < h for l, h in secs) and all(secs[i][1] <= secs[i + 1][0] for i in range(N - 1))
        assert 1 - sum(h - l for l, h in secs) == 2 * eta * sum(kap)

    # junctions: Lo_j (upper constraints of cell j tight at s_j) and Up_j (lower constraints of cell j+1)
    pts = [Fr(0)] + [c['hi'] for c in cells]
    J = []
    for j, s in enumerate(pts):
        Lo = set(tight_lines(cells[j - 1], es, s, upper=True)) if j > 0 else {BOX0}
        Up = set(tight_lines(cells[j], es, s, upper=False)) if j < N else {BOX1}
        if j == 0:
            Up |= set()                                                          # box s > 0 is among cell 1's constraints
        mLo, mUp = min(L[0] for L in Lo), min(L[0] for L in Up)
        assert mLo == mUp and len({L for L in Lo | Up if L[0] == mLo}) == 1                                    # (c)
        J.append(dict(s=s, lines=sorted(Lo | Up), Lo=Lo, Up=Up))
    slopes = [tuple(int(L[0]) for L in x['lines']) for x in J]
    assert slopes == [(0,), (2, 22), (28, 48), (34, 74), (0, 40)], slopes                                       # (d)
    assert all(L[0] * es + L[1] == x['s'] for x in J for L in x['lines'])
    # rates of thm:alt (ii): right of e* = spread(Up_j) = kappa_{j+1}, left = spread(Lo_j) = kappa_j
    kk = [0] + kap + [0]
    sides = []
    for j, x in enumerate(J):
        for sg in (1, -1):
            e1 = es + sg * 2 * eta
            top = min(L[0] * e1 + L[1] for L in x['Lo'])                         # end of cell j (or the box line)
            bot = max(L[0] * e1 + L[1] for L in x['Up'])                         # start of cell j + 1
            rate = kk[j + 1] if sg > 0 else kk[j]
            assert bot - top == rate * 2 * eta, (j, sg)                                                         # (e)
            if rate:
                sides.append(sg)
    assert sides == [1 if i % 2 == 0 else -1 for i in range(len(sides))], sides                                 # (b) alternation
    print(f'G* = {G}: cells {[(str(c["lo"]), str(c["hi"]), c["ell"]) for c in cells]}, kinks {kap}, chi = {chi}, '
          f'A_* = {Astar}, eta = {eta}; junction slopes {slopes}; gap sides {sides}')

    # ------------------------------------------------------------------ draw: x = (e - e*)/(2 eta) in [-1, 1]
    M = 61
    E = [es - 2 * eta + 4 * eta * Fr(k, M - 1) for k in range(M)]
    x = [float((e - es) / (2 * eta)) for e in E]
    fig, (ax, axb) = plt.subplots(2, 1, figsize=(5.6, 3.7), sharex=True,
                                  gridspec_kw=dict(height_ratios=[9, 1], hspace=0.06))
    for i, c in enumerate(cells):
        col = ORANGE_FILL if kap[i] else (BLUE_FILL if i % 2 else BLUE2)
        lo = [float(section(c, e)[0]) for e in E]
        hi = [float(section(c, e)[1]) for e in E]
        for a in (ax, axb):
            a.fill_between(x, lo, hi, color=col, lw=0)
            a.plot(x, lo, color=INK, lw=0.6)
            a.plot(x, hi, color=INK, lw=0.6)
        lab = (r'kinked, $\kappa = %d$' % kap[i]) if kap[i] else 'unkinked'
        lx, ly = LABEL_AT[i]
        ax.text(lx, ly, lab, va='center', ha='left', fontsize=8.5, color=INK)
    # every tight line, dashed across the window, slope labelled at its right end (left end if it leaves the frame)
    for xj in J:
        for (A, C) in xj['lines']:
            if (A, C) in (BOX0, BOX1):
                continue
            ys = [float(A * e + C) for e in E]
            ax.plot(x, ys, color=INK2, lw=0.55, ls=(0, (2.5, 2)), zorder=4)
            yr, yl = A * (es + 2 * eta) + C, A * (es - 2 * eta) + C
            if yr <= 1:
                ax.text(1.03, float(yr), '$%d$' % A, ha='left', va='center', fontsize=7.5, color=INK, clip_on=False)
            else:
                xl = -0.6
                ax.text(xl, float(A * (es + xl * 2 * eta) + C) - 0.003, '$%d$' % A, ha='center', va='top', fontsize=7.5,
                        color=INK)
    ax.text(1.03, 1.0, '$0$', ha='left', va='center', fontsize=7.5, color=INK, clip_on=False)
    ax.text(1.03, 1.035, 'slope', ha='left', va='center', fontsize=7.5, color=INK2, clip_on=False)
    # gap signs inside the wedges
    for j, xj in enumerate(J):
        for sg in (1, -1):
            rate = kk[j + 1] if sg > 0 else kk[j]
            if not rate:
                continue
            e1 = es + sg * 2 * eta * Fr(9, 10)
            top = min(L[0] * e1 + L[1] for L in xj['Lo'])
            bot = max(L[0] * e1 + L[1] for L in xj['Up'])
            ax.text(0.9 * sg, float(top + bot) / 2, '$+$' if sg > 0 else '$-$', ha='center', va='center',
                    fontsize=9, color=INK, zorder=5)
    for a in (ax, axb):
        a.axvline(0, color=INK2, lw=0.5, ls=(0, (3, 3)))
        a.set_xlim(-1, 1)
    ax.set_ylim(float(S_TOP_LO), 1.0)
    axb.set_ylim(0, float(S_BOT_HI))
    ax.set_yticks([float(c['lo']) for c in cells if c['lo'] >= S_TOP_LO] + [1.0])
    ax.set_yticklabels([tex_fr(c['lo']) for c in cells if c['lo'] >= S_TOP_LO] + ['$1$'])
    axb.set_yticks([0])
    axb.set_yticklabels(['$0$'])
    ax.set_ylabel('$s$')
    axb.set_xticks([-1, 0, 1])
    axb.set_xticklabels([r'$e^* - 2\eta$', r'$e^* = \frac{7}{20}$', r'$e^* + 2\eta$'])
    axb.set_xlabel(r'$e = 2G$', labelpad=1)
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
    for sp in ('top', 'right'):
        axb.spines[sp].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    ax.tick_params(axis='x', length=0)
    # break marks on the s-axis
    d = 0.012
    kw = dict(color=INK, clip_on=False, lw=0.7)
    ax.plot((-d * 1.5 - 1, d * 1.5 - 1), (float(S_TOP_LO) - 0.004, float(S_TOP_LO) + 0.004), **kw)
    axb.plot((-d * 1.5 - 1, d * 1.5 - 1), (float(S_BOT_HI) - 0.012, float(S_BOT_HI) + 0.012), **kw)
    for ext in ('pdf', 'png'):
        fig.savefig('figs/fig_fp.' + ext, dpi=200, bbox_inches='tight')
    print('wrote figs/fig_fp.{pdf,png}')


if __name__ == '__main__':
    main()
