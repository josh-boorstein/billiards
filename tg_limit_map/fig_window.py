"""[Deposit] Figure 2 of III (fig_window.pdf): the window test of Theorem 3.1 down Ralston's chain at theta_0 = 5/17 and 7/23, computed exactly
(asserts the chain's verdict = the cell test on A(theta_0) = T_G itself; the control 7/23 fires). Also imported by fig_rooms.py
and fig_uaxis.py (leg_cells). Paper III: "The limit map of perpendicular beams in right triangles III: one continued-fraction rule
for the staying finite points on the bottom strip of every scale". Research name: probes/s1089_tg1_figs.py, copied verbatim except
imports (deposit names), paths (data/ and figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run
through run_all.py. Its second figure, fig_rooms (the earlier version of Figure 1 of II, now fig_rooms.py), is kept but not run.

s1089 (queue s1075-b step 5, referee B B7 (b), (c)): two exact figures for the T_G I split.

fig:window  ([TGIB] §2, the window test of thm:WCFK): A(theta_0) down Ralston's chain, the rungs, the window W(theta_0) =
            [0, 1 - theta_0] and its edge, at a class point theta_0 = 5/17 = [0; 3, 2, 2] (the edge ends on the end of a rung
            at the third level) and at theta_0 = 7/23 = [0; 3, 3, 2], a_2 odd (the edge cuts a rung at the second level).
fig:rooms   ([TGI] §7, Theorem 2(iii)): the level mu_nu against the hit nu for one launch of each of the four cells at the
            class point G = 3/68 of scale K = 1 (xi = 34/3 = [11; 3]); rooms shaded.

Exact (Fractions). Partition: probes/s1037_window_engine.ak_cells (the Ralston recursion of [TGI] Lemma ralston). Checks
(assert): the chain's verdict = the cell test on the full partition; T_G itself at G = 1/(2(1 + theta_0)) (bottom strip of
scale -1) keeps every leg cell at levels <= 1 for 5/17 and sends a launch to level 2 for 7/23 (the control fires); at 3/68 the
leg has K + (3 + a_1)/2 = 4 cells, the gluing cell starts at s_K and has the level pattern of [TGIB] lem:classcells (i).
Writes probes/figs/s1089_fig_{window,rooms}.{pdf,png} -> tex/tg1b/fig_window.pdf, tex/tg1/fig_rooms.pdf."""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import math
import shutil
from fractions import Fraction as Fr

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.size'] = 9.5
matplotlib.rcParams['mathtext.fontset'] = 'stix'
matplotlib.rcParams['font.family'] = 'STIXGeneral'
import matplotlib.pyplot as plt

from window_engine import ak_cells

INK, INK2 = '#0b0b0b', '#52514e'
BLUE_FILL, BLUE2, ORANGE_FILL, GREY_FILL = '#cde2fb', '#a9cbf3', '#f6c3a9', '#e6e5e1'
H = Fr(1, 2)


def frac(x):
    return x - math.floor(x)


def tex_fr(x):
    return '$%d$' % x if x.denominator == 1 else r'$\frac{%d}{%d}$' % (x.numerator, x.denominator)


# ----------------------------------------------------------------------------------------------- the window test
def chain(theta0):
    """Levels of the window test. Each level: theta < 1/2, the edge e, the window side, the rung count, verdict or None."""
    th, e, side, levels = theta0, 1 - theta0, 'below', []
    while True:
        assert 0 < th < H
        t, r = th, 0
        while 0 < t < H:                       # rungs of absolute width 2 theta (Lemma ralston (R2), Lemma akpar)
            t = frac(t / (1 - 2 * t)); r += 1
        R = 2 * r * th
        lev = dict(theta=th, edge=e, side=side, rungs=r, R=R, verdict=None, nxt=t)
        levels.append(lev)
        if e <= R:
            lev['verdict'] = 'ok' if (e / (2 * th)).denominator == 1 else 'cut'
            return levels
        e2 = (e - R) / (1 - R)
        if t == 0:                              # the remainder is the non-returning atom
            lev['verdict'] = 'atom'; return levels
        if t == H:
            lev['verdict'] = 'cut'; return levels
        th, e, side = 1 - t, 1 - e2, ('above' if side == 'below' else 'below')   # flip (D)


def cell_test(theta0):
    """Direct: W(theta_0) = [0, 1 - theta_0] is a union of closed cells (no atom inside)."""
    e = 1 - theta0
    for a, b, k in ak_cells(theta0):
        if a < e < b:
            return False
        if b <= e and k != 'c':
            return False
    return True


# ----------------------------------------------------------------------------------------------- T_G itself
def sgn(y):
    return 1 if y > 0 else -1


def tg_levels(G, s, cap=20000):
    mu, y = 0, s / 2
    out = [0]
    for _ in range(cap):
        m2 = mu + sgn(y)
        y2 = 2 * (y - m2 * G - math.floor(y - m2 * G + H)) - y
        if (m2, y2) == (-mu - sgn(y), y):
            return out
        mu, y = m2, y2
        out.append(mu)
    return None


def leg_cells(G):
    """Exact cells at rational G = p/q, q even: T_G is a translation on each lattice interval of width 2/q in s
    ([TGI] Lemma tgparity's proof), so one launch per interval, merged by itinerary."""
    q = G.denominator
    assert q % 2 == 0
    cells = []
    for i in range(q // 2):
        lo, hi = Fr(2 * i, q), Fr(2 * i + 2, q)
        lv = tg_levels(G, (lo + hi) / 2)
        if cells and cells[-1][2] == lv:
            cells[-1][1] = hi
        else:
            cells.append([lo, hi, lv])
    return cells


def check_window(theta0, in_class):
    levels = chain(theta0)
    assert (levels[-1]['verdict'] == 'ok') == cell_test(theta0) == in_class, (theta0, levels[-1])
    G = 1 / (2 * (1 + theta0))
    top = max(max(lv) for _, _, lv in leg_cells(G) if lv is not None)
    closes = all(lv is not None for _, _, lv in leg_cells(G))
    assert (top <= 1 and closes) == in_class, (theta0, top)
    return levels


def fig_window():
    exs = [(Fr(5, 17), r'$\theta_0 = \frac{5}{17} = [0; 3, 2, 2]$', True),
           (Fr(7, 23), r'$\theta_0 = \frac{7}{23} = [0; 3, 3, 2]$', False)]
    data = [(check_window(t, c), lab, c) for t, lab, c in exs]
    nrow = max(len(d[0]) for d in data)
    fig, axes = plt.subplots(1, 2, figsize=(6.3, 0.95 + 1.0 * nrow))
    for ax, (levels, lab, ok) in zip(axes, data):
        Y = lambda k: -1.0 * k
        for k, lev in enumerate(levels):
            th, y0 = lev['theta'], Y(k)
            for a, b, kind in ak_cells(th):
                is_rung = kind == 'c' and b <= lev['R'] and (b - a) == 2 * th
                col = ORANGE_FILL if kind != 'c' else (BLUE_FILL if is_rung else GREY_FILL)
                ax.add_patch(plt.Rectangle((float(a), y0 - 0.16), float(b - a), 0.32, fc=col, ec='white', lw=1.2))
            wa, wb = (0, lev['edge']) if lev['side'] == 'below' else (lev['edge'], 1)
            ax.plot([float(wa), float(wb)], [y0 + 0.26] * 2, color=INK, lw=1.6, solid_capstyle='butt')
            ax.plot([float(lev['edge'])] * 2, [y0 - 0.24, y0 + 0.30], color=INK, lw=1.0)
            ax.text(-0.03, y0, tex_fr(th), ha='right', va='center', fontsize=10.5, color=INK)  # s1093 referee B (B) B17: row labels legible at print size
            if lev['verdict'] is None:          # the remainder maps, flipped, onto the next level
                R = float(lev['R'])
                ax.plot([R, 1], [y0 - 0.17, Y(k + 1) + 0.17], color=INK2, lw=0.5, ls=(0, (3, 2)))
                ax.plot([1, 0], [y0 - 0.17, Y(k + 1) + 0.17], color=INK2, lw=0.5, ls=(0, (3, 2)))
        last = levels[-1]
        msg = 'edge ends a rung' if last['verdict'] == 'ok' else 'edge cuts a rung'
        ax.text(float(last['edge']), Y(len(levels) - 1) - 0.42, msg, ha='center', va='top', fontsize=8.5, color=INK)
        ax.set_title(lab, fontsize=9.5)
        ax.set_xlim(-0.18, 1.02)
        ax.set_ylim(Y(nrow - 1) - 0.65, 0.55)
        ax.axis('off')
    fig.tight_layout()
    for ext in ('pdf', 'png'):
        fig.savefig('figs/fig_window.' + ext, dpi=200, bbox_inches='tight')
    return data


# ----------------------------------------------------------------------------------------------- the rooms
def fig_rooms():
    G, K, a1 = Fr(3, 68), 1, 3
    assert 1 / (2 * G) == 11 + Fr(1, a1)                        # xi = [c_1; 3], c_1 = 11
    sK = 2 * (K + 1) * (K + 2) * G
    cells = leg_cells(G)
    assert len(cells) == K + (3 + a1) // 2 == 4, cells
    glue = [c for c in cells if c[0] == sK]
    assert len(glue) == 1
    lv = glue[0][2]
    head = [min(n, 2 * K + 4 - n) for n in range(2 * K + 5)]
    assert lv[:2 * K + 5] == head, lv                                   # climb to level K + 2 and back to 0
    core = lv[2 * K + 4:len(lv) - 2 * K - 3]
    assert all(x == (i % 2) for i, x in enumerate(core)), core          # room 0: levels alternate 0, 1
    assert lv[-(2 * K + 3):] == lv[1:2 * K + 4][::-1]                  # the climb, reversed
    assert all(c[1] <= sK for c in cells if c[0] < sK) and all(max(c[2]) <= K + 2 for c in cells)

    widths = [len(c[2]) + 1.5 for c in cells]
    fig, axes = plt.subplots(1, len(cells), figsize=(6.3, 2.2), sharey=True,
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
    fig.supxlabel(r'hit $\nu$', fontsize=9.5, y=-0.06)
    for ext in ('pdf', 'png'):
        fig.savefig('figs/s1089_fig_rooms.' + ext, dpi=200, bbox_inches='tight')
    return cells


if __name__ == '__main__':
    d = fig_window()
    for levels, lab, ok in d:
        print(lab, [(str(l['theta']), str(l['edge']), l['side'], l['rungs'], l['verdict']) for l in levels])
    print('ALL_OK')
