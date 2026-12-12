"""[Deposit] Figure 4 of II (fig_blocks.pdf): the normal form of Theorem 4.2 at G = 3/68 and 7/108, computed exactly, with its asserts (the
tiling, Phi an involution on each block, the theorem's prediction = the T_G orbit at 1008 launches at each G; a control with the
blocks reversed fires). Paper II: "The limit map of perpendicular beams in right triangles II: rooms and the Aaronson--Keane
walk". Research name: probes/s1091_figsA_blocks.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under
tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1091 (queue s1090-d, referee A R14 (d), T_G I (A)): THE NORMAL FORM of Theorem `thm:NFK` (Thm 7.2) drawn at two class
points of scale K = 1 — [0, B] tiled by the blocks of lengths G_{K+1}, ..., G_0, each cut into the cells of A(theta_j) read in
its chart t_j, Phi drawn as arcs (each cell reflected in its centre), I_0, and the fold / climb / continue zones of the landing
v = Phi(u).

  (a) G = 3/68 (xi = 34/3, the bottom strip of scale 1; the point of fig:rooms): B = 27/68 < 1/2, the continuation zone is
      empty, I_0 = (25/68, 27/68) is the one cell of A(1/3) in block 0, every walk is one excursion, and it folds. These are the
      launches of fig:rooms' cell (9/17, 10/17).
  (b) G = 7/108 (xi = 54/7, the upper strip of scale 1): B = 63/108 > 1/2, the continuation zone (45/108, 63/108] is
      nonempty and a walk is a ping-pong of Phi with u -> 1 - u; one walk drawn, u_0 -> v_0 -> u_1 = 1 - v_0 -> ... (three
      excursions, blocks 1, 0, 1, then it folds).
Every endpoint is exact (Fractions) from the definitions of Section `sec:rooms` §7.2: G_j = (2j + 1)G, Sigma_j =
sum_{i > j} G_i, B = Sigma_0 + G = (K + 2)^2 G, chart t_j(u) = 1 - (u - Sigma_j)/G_j, theta_j = {1/(2G_j)}, Phi = Psi_{theta_j}
in the chart (Cor. `cor:cellrefl`: reflection of each cell of A(theta_j) in its centre), I_0 = (1/2 - (K+2)G, min(B, 1 - B)),
zones of v: climb v < 1/2 - (K+2)G, fold [1/2 - (K+2)G, 1 - B], continue (1 - B, B]. A(theta) from Ralston's rules
(Lemma `lem:ralston`) via probes/s1037_window_engine.ak_cells. Reading of the definitions: u = s/2 + 1/2 - B is the top-room
phase of the launch s (Thm `thm:NFK` (ii)); a launch with u in [B, 1 - B) folds at once.

ASSERTS (each would fire if the figure were wrong):
  (a) the blocks [Sigma_j, Sigma_j + G_j], j = K+1, ..., 0, are consecutive, start at 0 and end at B = (K + 2)^2 G;
  (b) Phi maps each block to itself and is an involution (every grid point of [0, B] off the non-returning atoms);
  (c) Thm `thm:NFK`'s prediction (fold below level K+2 for s < s_K; fold at once; the walk: climb / fold / continue / never)
      AGREES WITH THE EXACT T_G ORBIT (Def. `def:TG`, Fractions, cap 20000 steps) at all 1008 launches s = k/1009 at both G:
      fold => folds with max level <= K + 2 (< K + 2 below s_K); climb => reaches level K + 3, levels <= K + 2 before; never
      => no fold within the cap;
  (d) CONTROL that fires: with the blocks in reverse order (G_0 first) the prediction disagrees with T_G on some launch;
  (e) at G = 3/68 the walking launches are exactly s in (9/17, 10/17) (fig:rooms' room-0 cell); at G = 7/108 the drawn walk
      has blocks (1, 0, 1) and folds.
Not a measurement; a figure only, no claim registered.
Usage: python probes/s1091_figsA_blocks.py -> probes/figs/s1091_A_blocks.{pdf,png} -> tex/tgr/fig_blocks.pdf (s1101;
  s1101 referee B B17 (e): v_i and the flips 1 - v_i labelled in panel (b))
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import math
from fractions import Fraction as Fr

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.size'] = 9.5
matplotlib.rcParams['mathtext.fontset'] = 'stix'
matplotlib.rcParams['font.family'] = 'STIXGeneral'
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Rectangle, FancyArrowPatch

from window_engine import ak_cells

INK, INK2 = '#0b0b0b', '#52514e'
BLUE_FILL, BLUE2, ORANGE_FILL, GREY_FILL = '#cde2fb', '#a9cbf3', '#f6c3a9', '#e6e5e1'
H = Fr(1, 2)
P = 1009                                   # launches k/P: off every cut point (denominators of cuts divide 2q)
CAP = 20000


def frac(x):
    return x - math.floor(x)


def tex_fr(x):
    return '$%d$' % x if x.denominator == 1 else r'$\frac{%d}{%d}$' % (x.numerator, x.denominator)


# ------------------------------------------------------------------------------------------- the normal form
def setup(G, K, reverse=False):
    Gj = [(2 * j + 1) * G for j in range(K + 2)]
    order = list(range(K + 1, -1, -1))                     # blocks along [0, B]: j = K+1, ..., 0
    if reverse:
        order = order[::-1]                                # the control: blocks in the wrong order
    Sig, pos = {}, Fr(0)
    for j in order:
        Sig[j] = pos
        pos += Gj[j]
    B = (K + 2) ** 2 * G
    th = [frac(1 / (2 * g)) for g in Gj]
    return dict(G=G, K=K, Gj=Gj, Sig=Sig, B=B, th=th, A=[ak_cells(t) for t in th], order=order)


def block_of(D, u):
    for j in D['order']:
        if D['Sig'][j] <= u <= D['Sig'][j] + D['Gj'][j]:
            return j
    raise ValueError(u)


def Phi(D, u):
    """(Phi(u), block j); Phi(u) = None if t_j(u) is in the non-returning set of A(theta_j)."""
    j = block_of(D, u)
    S, g = D['Sig'][j], D['Gj'][j]
    t = 1 - (u - S) / g
    for a, b, k in D['A'][j]:
        if a < t < b:
            if k != 'c':
                return None, j
            return S + g * (1 - (a + b - t)), j
    raise ValueError(('on a cut', u))


def walk(D, s, maxst=200):
    G, K, B = D['G'], D['K'], D['B']
    if s < 2 * (K + 1) * (K + 2) * G:
        return 'foldlow', []
    u = s / 2 + H - B
    if B <= u < 1 - B:
        return 'fold', []
    lo = H - (K + 2) * G
    assert lo < u < min(B, 1 - B)                          # u in I_0
    st = []
    for _ in range(maxst):
        v, j = Phi(D, u)
        st.append((u, v, j))
        if v is None:
            return 'never', st
        if v < lo:
            return 'climb', st
        if v <= 1 - B:
            return 'fold', st
        assert 1 - B < v <= B
        u = 1 - v
    raise RuntimeError('walk too long')


# ------------------------------------------------------------------------------------------- T_G itself (Def. def:TG)
def orbit(G, s, top):
    """exact T_G orbit of the launch (0, s/2): ('fold', max level) | ('climb', max level before reaching top) |
    ('never', max level) when no fold within CAP steps."""
    mu, y, mx = 0, s / 2, 0
    for _ in range(CAP):
        sg = 1 if y > 0 else -1
        m2 = mu + sg
        y2 = 2 * (y - m2 * G - math.floor(y - m2 * G + H)) - y
        if (m2, y2) == (-mu - sg, y):
            return 'fold', mx
        mu, y = m2, y2
        if mu >= top:
            return 'climb', mx
        mx = max(mx, mu)
    return 'never', mx


def agree(D, s):
    K = D['K']
    pred, st = walk(D, s)
    got, mx = orbit(D['G'], s, K + 3)
    if pred == 'foldlow':
        return got == 'fold' and mx < K + 2
    return got == pred and mx <= K + 2


def verify(G, K):
    D = setup(G, K)
    order = D['order']
    assert D['Sig'][order[0]] == 0 and D['Sig'][order[-1]] + D['Gj'][order[-1]] == D['B'] == (K + 2) ** 2 * G   # (a)
    assert all(D['Sig'][order[i]] + D['Gj'][order[i]] == D['Sig'][order[i + 1]] for i in range(len(order) - 1))
    assert D['B'] == sum(D['Gj'])
    for k in range(1, 4 * P):                                                                             # (b)
        u = D['B'] * Fr(k, 4 * P)
        v, j = Phi(D, u)
        if v is None:
            continue
        assert block_of(D, v) == j and Phi(D, v)[0] == u
    tally, bad = {}, 0
    for k in range(1, P):
        s = Fr(k, P)
        ok = agree(D, s)                                                                                  # (c)
        bad += not ok
        pred, st = walk(D, s)
        key = (pred, tuple(j for _, _, j in st))
        tally[key] = tally.get(key, []) + [s]
    assert bad == 0, (G, bad)
    Drev = setup(G, K, reverse=True)
    nrev = 0
    for k in range(1, P):
        try:
            nrev += not agree(Drev, Fr(k, P))
        except (AssertionError, ValueError):
            nrev += 1
    assert nrev > 0, 'control did not fire'                                                               # (d)
    return D, tally, nrev


# ------------------------------------------------------------------------------------------- drawing
def draw_panel(ax, D, title, walk_s=None):
    G, K, B = D['G'], D['K'], D['B']
    q = G.denominator
    lo, Bc = H - (K + 2) * G, 1 - B
    xmax = float(max(B, 1 - B)) + 0.015
    Y0, h = 0.0, 0.3                                        # the block bar
    for j in D['order']:
        S, g = D['Sig'][j], D['Gj'][j]
        n = 0
        for a, b, kind in D['A'][j]:
            ua, ub = S + g * (1 - b), S + g * (1 - a)        # chart t_j reverses orientation
            col = ORANGE_FILL if kind != 'c' else (BLUE_FILL if n % 2 == 0 else BLUE2)
            n += kind == 'c'
            ax.add_patch(Rectangle((float(ua), Y0), float(ub - ua), h, fc=col, ec='white', lw=0.6, zorder=2))
            if kind == 'c':                                 # Phi: the cell reflected in its centre
                w = float(ub - ua)
                for f in (1.0, 0.5):
                    ax.add_patch(Arc((float(ua + ub) / 2, Y0 + h), w * f, min(0.7, 5 * w) * f, theta1=0, theta2=180,
                                     color=INK2, lw=0.45, zorder=3))
        ax.add_patch(Rectangle((float(S), Y0), float(g), h, fill=False, ec=INK, lw=0.9, zorder=4))
        lab = r'$G_{%d}$' % j + (r', $\theta_{%d} = $' % j + tex_fr(D['th'][j]) if g > Fr(1, 12) else '')
        ax.text(float(S + g / 2), Y0 - 0.2, lab, ha='center', va='top', fontsize=8, color=INK)
        if g <= Fr(1, 12):
            ax.text(float(S + g / 2), Y0 - 0.37, r'$\theta_{%d} = $' % j + tex_fr(D['th'][j]), ha='center', va='top',
                    fontsize=7, color=INK)

    def bracket(a, b, y, lab, lw=1.0):
        ax.plot([float(a), float(b)], [y, y], color=INK, lw=lw, solid_capstyle='butt')
        for x in (a, b):
            ax.plot([float(x)] * 2, [y - 0.04, y + 0.04], color=INK, lw=0.7)
        ax.text(float(a + b) / 2, y - 0.06, lab, ha='center', va='top', fontsize=7.5, color=INK)
    y1, y2 = -0.68, -1.05                                   # zones of the landing v, and of the start u
    ax.text(-0.012, y1, r'$v$', ha='right', va='center', fontsize=9)
    ax.text(-0.012, y2, r'$u$', ha='right', va='center', fontsize=9)
    bracket(0, lo, y1, 'climb')
    bracket(lo, Bc, y1, 'fold')
    if Bc < B:
        bracket(Bc, B, y1, 'continue')
    bracket(lo, min(B, 1 - B), y2, r'$I_0$', lw=2.2)
    if B < 1 - B:
        bracket(B, 1 - B, y2, 'folds at once')
    if walk_s is not None:                                  # one walk: Phi above the bar, the flip u -> 1 - v below it
        pred, st = walk(D, walk_s)
        aw = dict(arrowstyle='-|>', mutation_scale=7, shrinkA=0, shrinkB=0)

        def hook(a, b, y0, y, lw, ls):
            ax.plot([a, a, b], [y0, y, y], color=INK, lw=lw, ls=ls, zorder=6, solid_capstyle='butt')
            ax.annotate('', xy=(b, y0), xytext=(b, y), arrowprops=dict(color=INK, lw=lw, **aw), zorder=6)
        for i, (u, v, j) in enumerate(st):
            fu, fv = float(u), float(v)
            top = Y0 + h + 0.12 + 0.14 * i
            hook(fu, fv, Y0 + h, top, 0.9, '-')
            ax.plot([fu], [Y0 + h], 'o', ms=2.2, color=INK, zorder=7)
            ax.text(fu, top + 0.02, r'$u_{%d}$' % i, ha='center', va='bottom', fontsize=7.5, zorder=7)
            if i + 1 < len(st):
                ax.text(fv, top + 0.02, r'$v_{%d}$' % i, ha='center', va='bottom', fontsize=7.5, zorder=7)   # s1101 B17 (e)
                yd = Y0 - 0.07 - 0.09 * i
                hook(fv, float(1 - v), Y0, yd, 0.7, (0, (3, 2)))
                xr, xl = max(fv, float(1 - v)), min(fv, float(1 - v))      # label at an outer end, sides alternate
                ax.text(xr + 0.005 if i % 2 == 0 else xl - 0.005, yd, r'$1 - v_{%d}$' % i, ha='left' if i % 2 == 0 else 'right',
                        va='center', fontsize=6.5, color=INK2, zorder=7)
            else:
                ax.plot([fv, fv], [Y0, y1], color=INK, lw=0.8, zorder=6)
                ax.plot([fv], [y1], 'o', ms=2.4, color=INK, zorder=7)
                ax.text(fv + 0.004, y1 + 0.04, r'$v_{%d}$' % i, ha='left', va='bottom', fontsize=7.5)
    ticks = sorted({Fr(0), lo, B, 1 - B, H} | {D['Sig'][j] for j in D['order']})
    labs, last = [], None
    for t in ticks:                                         # common denominator q, so the sums can be read off
        lab = '$0$' if t == 0 else r'$\frac{%d}{%d}$' % (t * q, q)
        stag = last is not None and t - last < Fr(3, 100)
        last = None if stag else t
        labs.append((lab, stag))
    ax.set_xticks([float(t) for t in ticks])
    ax.set_xticklabels([('\n' + l) if stag else l for l, stag in labs], fontsize=7.5)   # stagger crowded labels
    ax.set_xlim(-0.02, xmax)
    ax.set_ylim(-1.3, 1.0)
    ax.set_yticks([])
    for sp in ('top', 'right', 'left'):
        ax.spines[sp].set_visible(False)
    ax.spines['bottom'].set_position(('data', -1.3))
    ax.set_title(title, fontsize=9.5, loc='left')


def main():
    out = {}
    for G in (Fr(3, 68), Fr(7, 108)):
        D, tally, nrev = verify(G, 1)
        out[G] = (D, tally)
        print(f'G = {G}: B = {D["B"]}, blocks {[(j, str(D["Sig"][j]), str(D["Sig"][j] + D["Gj"][j])) for j in D["order"]]}, '
              f'theta {[str(t) for t in D["th"]]}, I_0 = ({H - 3 * G}, {min(D["B"], 1 - D["B"])}); '
              f'all {P - 1} launches agree with T_G; reversed-block control disagrees on {nrev}')
        for key, ss in sorted(tally.items(), key=lambda kv: -len(kv[1])):
            print(f'    {key}: {len(ss)} launches, s in [{float(min(ss)):.4f}, {float(max(ss)):.4f}]')
    # (e)
    D68, t68 = out[Fr(3, 68)]
    walkers = sorted(s for key, ss in t68.items() if key[1] for s in ss)
    assert all(Fr(9, 17) < s < Fr(10, 17) for s in walkers) and all(not (Fr(9, 17) < Fr(k, P) < Fr(10, 17)) or Fr(k, P) in walkers
                                                                    for k in range(1, P))
    D100, t100 = out[Fr(7, 108)]
    ss = t100[('fold', (1, 0, 1))]
    ws = ss[len(ss) // 2]
    assert walk(D100, ws)[0] == 'fold' and [j for _, _, j in walk(D100, ws)[1]] == [1, 0, 1]
    print(f'drawn walk at G = 7/108: s = {ws}, stages {[(str(u), str(v), j) for u, v, j in walk(D100, ws)[1]]}')

    fig, axes = plt.subplots(2, 1, figsize=(6.3, 4.8), gridspec_kw=dict(hspace=0.6))
    draw_panel(axes[0], D68, r'(a) $G = \frac{3}{68}$, $K = 1$ (bottom strip): one excursion')
    draw_panel(axes[1], D100, r'(b) $G = \frac{7}{108}$, $K = 1$ (upper strip): a walk $u_0 \to u_1 \to u_2$', walk_s=ws)
    for ext in ('pdf', 'png'):
        fig.savefig('figs/fig_blocks.' + ext, dpi=200, bbox_inches='tight')
    print('wrote figs/fig_blocks.{pdf,png}')


if __name__ == '__main__':
    main()
