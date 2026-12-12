"""[Deposit] Figure 4 of III (fig_classpoint.pdf): the cells near G* = 5/52 over |G - G*| <= eta = 1/2392, exactly, with its asserts (4 cells;
the only kinked cell is the lowest above s_K, tight slopes 2, 28 and 18, 44, kink q/2 = 26; uncovered length). Paper III: "The
limit map of perpendicular beams in right triangles III: one continued-fraction rule for the staying finite points on the bottom
strip of every scale". Research name: probes/s1091_figsB_classpoint.py, copied verbatim except imports (deposit names), paths
(data/ and figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1091 (queue s1090-d, referee A on (B) R19 (b)) — figure: the atlas near a class point, drawn EXACTLY from the cells'
constraint lines (the machinery of probes/s1075_fig_finite_point.py, the prequel's fig:fp). A FIGURE, no claim.

OBJECT. G* = 5/52 (q = 52), xi* = 26/5 = [5; 5], a point of eq:rule at K = 0 (c_0 = 5, a_1 = 5, n = 1). Theorem 1 (iii):
K + (3 + a_1)/2 = 4 cells, exactly one kinked, the gluing cell C_g = lowest cell above s_K = 4G* = 5/13, with kink q/2 = 26.
lem:classcells (ii): at s_K exactly two constraints are tight, the O-graze p_{K+1} = 0 (line s = (K+1)(K+2)e = 2e) and the
A-graze t_{nu_0} = +-1, nu_0 = q/2 - (K+1)(K+2) = 24 (line of slope 2(K+1)(K+2) + nu_0 = 28); their slopes in (e, s) differ by
q/2. The leg is drawn over |G - G*| <= eta = 1/(q A_*) (T_G I Cor. geom (iii), [TG-ETA]: the sections stay non-empty and
ordered and leave uncovered exactly 2|G - G*| sum(kappa)), so every drawn boundary is a constraint line of the cell.

ASSERTS (each fires if the figure were wrong):
  - G* is a finite point (exact partition, s1021_finite_atlas.cells_at), with 4 cells (Theorem 1 (iii) count);
  - the cell with two tight lines is exactly the lowest cell above s_K; its lower tight slopes are {(K+1)(K+2), (K+1)(K+2) +
    q/2} = {2, 28} (lem:classcells (ii)), and at its upper end the spread is again q/2 (thm:alt (ii)); every other end in (0, 1)
    carries one tight line (kink 0), so sum(kappa) = q/2, chi = 1 (cor:classk1);
  - at G* +- eta the sections are non-empty and ordered, the uncovered length is 2 eta (q/2) = q eta exactly, and it sits
    ONLY at the two ends of C_g: the other junctions stay closed (single graze);
  - the two gaps open on opposite sides of G* (lower end for G > G*, upper end for G < G*: the alternation of Theorem I.1).
Output probes/figs/s1091_B_classpoint.{pdf,png}. Not copied into tex/.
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
GSTAR, K, A1 = Fr(5, 52), 0, 5
SMIN, SMAX = Fr(1, 3), Fr(3, 5)


def section(cell, e):
    lo, hi = Fr(-10**9), Fr(10**9)
    for (a, b, c), _ in cell['cons']:
        v = -(a * e + c) / b
        lo, hi = (max(lo, v), hi) if b > 0 else (lo, min(hi, v))
    return lo, hi


def main():
    G = GSTAR
    q, e = G.denominator, 2 * G
    c = (K + 2) * (K + 3) - 1
    assert 1 / (2 * G) == c + Fr(1, A1)
    sK = 2 * (K + 1) * (K + 2) * G
    cells, st = cells_at(G, 4000)
    assert st == 'finite', st
    cells.sort(key=lambda x: x['lo'])
    assert len(cells) == K + (3 + A1) // 2, len(cells)
    lower = [sorted(L[0] for L in tight_lines(x, e, x['lo'], upper=False)) for x in cells]
    upper = [sorted(L[0] for L in tight_lines(x, e, x['hi'], upper=True)) for x in cells]
    kap = [lo[-1] - lo[0] for lo in lower]
    assert all(kap[i] == upper[i][-1] - upper[i][0] for i in range(len(cells)))       # same kink at both ends
    g = [i for i, k in enumerate(kap) if k]
    assert len(g) == 1 and cells[g[0]]['lo'] == sK, (kap, sK)                         # the gluing cell
    ig = g[0]
    nu0 = q // 2 - (K + 1) * (K + 2)
    assert lower[ig] == [(K + 1) * (K + 2), 2 * (K + 1) * (K + 2) + nu0] and kap[ig] == q // 2, lower[ig]
    for i, x in enumerate(cells):                                                     # one line at every other end
        if i != ig:
            assert (x['lo'] == 0 or len(lower[i]) == 1) and (x['hi'] == 1 or len(upper[i]) == 1), (i, lower[i], upper[i])
    Astar = max(Fr(-a, b) for x in cells for (a, b, _), _t in x['cons'])
    eta = Fr(1, q * Astar)
    gaps = {}
    for sg in (1, -1):
        secs = [section(x, 2 * (G + sg * eta)) for x in cells]
        assert all(l < h for l, h in secs) and all(secs[i][1] <= secs[i + 1][0] for i in range(len(secs) - 1))
        assert secs[0][0] == 0 and secs[-1][1] == 1
        assert 1 - sum(h - l for l, h in secs) == 2 * eta * sum(kap) == q * eta
        gaps[sg] = [i for i in range(len(secs) - 1) if secs[i + 1][0] > secs[i][1]]
    assert gaps[1] == [ig - 1] and gaps[-1] == [ig], gaps          # lower end opens for G > G*, upper end for G < G*
    print(f'G* = {G}, xi* = [{c}; {A1}]: cells {[(str(x["lo"]), str(x["hi"]), x["ell"]) for x in cells]}; kinks {kap}; '
          f'C_g lower slopes {lower[ig]}, upper slopes {upper[ig]}; nu_0 = {nu0}; A_* = {Astar}, eta = {eta}; '
          f'gaps (junction index) G>G*: {gaps[1]}, G<G*: {gaps[-1]}')

    N = 81
    Gs = [G - eta + 2 * eta * Fr(k, N - 1) for k in range(N)]
    x = [float((gg - G) / eta) for gg in Gs]
    fig, ax = plt.subplots(figsize=(5.6, 3.4))
    for i, cl in enumerate(cells):
        if cl['hi'] < SMIN or cl['lo'] > SMAX:
            continue
        lo = [max(float(section(cl, 2 * gg)[0]), float(SMIN)) for gg in Gs]
        hi = [min(float(section(cl, 2 * gg)[1]), float(SMAX)) for gg in Gs]
        col = ORANGE_FILL if kap[i] else (BLUE_FILL if i % 2 else BLUE2)
        ax.fill_between(x, lo, hi, color=col, lw=0)
        ax.plot(x, lo, color=INK, lw=0.6)
        ax.plot(x, hi, color=INK, lw=0.6)
        mid = (max(cl['lo'], SMIN) + min(cl['hi'], SMAX)) / 2
        lab = (r'$C_g$, kink $q/2 = %d$' % kap[i]) if kap[i] else ('rung' if cl['hi'] <= sK else 'unkinked')
        ax.text(0.04 if kap[i] else -0.97, float(mid), lab, va='center', ha='left', fontsize=8.5, color=INK)
    # the two tight lines at each end of C_g, extended across the window (dashed), labelled by their e-slopes
    cg = cells[ig]
    for s0, slopes, side in ((cg['lo'], lower[ig], 'lo'), (cg['hi'], upper[ig], 'hi')):
        for A in slopes:
            # s = s0 + A (e - e*) = s0 + 2 A (G - G*)
            ys = [float(s0 + 2 * A * (gg - G)) for gg in Gs]
            ax.plot(x, ys, color=INK2, lw=0.5, ls=(0, (3, 2)))
            xe = 0.45 if (side == 'lo') else -0.45
            ye = float(s0 + 2 * A * eta * xe)
            above = (A == slopes[-1]) == (xe > 0)          # the steeper line is the higher one right of G*
            ax.text(xe, ye + (0.004 if above else -0.004), r'$%d$' % A, fontsize=8, color=INK,
                    ha='center', va='bottom' if above else 'top')
    # gap signs inside the wedges
    for sg, idx in ((1, ig - 1), (-1, ig)):
        top = section(cells[idx], 2 * (G + sg * eta))[1]
        bot = section(cells[idx + 1], 2 * (G + sg * eta))[0]
        ax.text(0.86 * sg, float(top + bot) / 2, 'gap', ha='center', va='center', fontsize=8, color=INK)
    ax.axvline(0, color=INK2, lw=0.5, ls=(0, (3, 3)))
    ax.set_xlim(-1, 1)
    ax.set_ylim(float(SMIN), float(SMAX))
    ax.set_xticks([-1, 0, 1])
    ax.set_xticklabels([r'$G^* - \eta$', r'$G^* = \frac{5}{52}$', r'$G^* + \eta$'])
    yt = [cl['lo'] for cl in cells if SMIN < cl['lo'] < SMAX]
    ax.set_yticks([float(v) for v in yt])
    ax.set_yticklabels([r'$\frac{%d}{%d}$' % (v.numerator, v.denominator) for v in yt])
    ax.set_ylabel('$s$')
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    for ext in ('pdf', 'png'):
        fig.savefig('figs/fig_classpoint.' + ext, dpi=200, bbox_inches='tight')
    print('wrote figs/fig_classpoint.{pdf,png}\nALL_OK')


if __name__ == '__main__':
    main()
