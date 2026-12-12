"""[Deposit] Figure 3 of III (fig_uaxis.pdf): the phase axis u of Theorem II.4.2 on the three strips of scale 1 at theta_0 = 5/17, drawn to
scale, with its asserts (block tiling, strip coincidences, I_0 = W(theta_0) on the bottom strip; against T_G: 5 cells at 17/384,
the atom never closes at 17/316). Paper III: "The limit map of perpendicular beams in right triangles III: one continued-fraction
rule for the staying finite points on the bottom strip of every scale". Research name: probes/s1091_figsB_uaxis.py, copied
verbatim except imports (deposit names), paths (data/ and figs/ under tg_limit_map/; no copy into the paper's source tree) and
this paragraph. Run through run_all.py.

s1091 (queue s1090-d, referee A on (B) R19 (a)) — schematic of the u-axis for the three strip types. A FIGURE, no claim.

Drawn to scale at one exact G per strip type, all at K = 1 and the SAME theta_0 = {xi} = 5/17 = [0; 3, 2, 2] (the class point of
fig:window), so A(theta_0) is the same partition in all three rows and only its position relative to I_0 and the fold zone
changes with the integer part of xi:
  bottom strip  xi = 11 + 5/17 = [11; 3, 2, 2],  G = 17/384   (a point of eq:rule: Theorem thm:WCFK, proof "The window")
  middle strip  xi =  9 + 5/17,                  G = 17/316   (Theorem thm:empty (i))
  upper strip   xi =  7 + 5/17,                  G = 17/248   (no theorem; B > 1/2, the continuation zone is non-empty)
All three have 4 | q, as a finite point must (T_G I Theorem rational), so the middle-strip row is a candidate the proof excludes.

Objects (tg1b.tex sec:fromI "Rooms and the normal form", proofs of thm:WCFK and thm:empty (i)):
  B = (K+2)^2 G; blocks [Sigma_j, Sigma_j + G_j], G_j = (2j+1)G, Sigma_j = G_{j+1} + ... + G_{K+1}, tile [0, B]; room 0's block is
  [B - G, B]; a launch s > s_K arrives at phase u = s/2 + 1/2 - B, so u runs over (1/2 - (K+2)G, 1 - B); of these,
  u in [B, 1 - B) folds at once and the rest is I_0 = (1/2 - (K+2)G, min(B, 1 - B)); a landing v = Phi(u) climbs if
  v < 1/2 - (K+2)G, folds if v in [1/2 - (K+2)G, 1 - B], continues (repeats the walk from 1 - v) if v > 1 - B, i.e. on (1 - B, B].
  Chart on room 0's block: v = t_0(u) = (B - u)/G; A(theta_0) and the window W(theta_0) = [0, 1 - theta_0] live in v.
  The strip boundaries are the two coincidences  1/2 - (K+2)G = B - G  <=>  xi = c_K   and   B = 1/2  <=>  xi = (K+2)^2.

ASSERTS (each fires if the figure were wrong):
  - the blocks tile [0, B] and block 0 is [B - G, B]; the strip type read from xi agrees with the two inequalities above;
  - bottom: I_0 lies in block 0 and its chart image is exactly (0, 1 - theta_0) = interior of W(theta_0); W(theta_0) is a union of
    cells of A(theta_0) (edge = a cell end, atom outside W);
  - middle: atom of A(theta_0) (chart image) is inside block 0, inside I_0 and inside the fold zone;
  - upper: B > 1/2 and block 0 lies inside the continuation zone (1 - B, B];
  - against T_G ITSELF (exact, probes/s1089_tg1_figs.leg_cells, one launch per lattice interval of width 2/q): at the bottom point
    every leg cell closes with levels <= K + 2 and there are K + (3 + a_1 + a_3)/2 = 5 cells (Theorem 1 (iii)); at the middle point
    the atom's image s = 4B - 1 - 2Gv, v in the atom, is a lattice interval of launches that never close (within 20000 steps)
    and never leave the levels <= K + 2 (the proof's reason; the control that fires). The one other non-closing interval there
    climbs to level K + 3 and beyond (it is not what the proof uses; reported, asserted to climb).
Output probes/figs/s1091_B_uaxis.{pdf,png}. Not copied into tex/.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
from fractions import Fraction as Fr

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.size'] = 9
matplotlib.rcParams['mathtext.fontset'] = 'stix'
matplotlib.rcParams['font.family'] = 'STIXGeneral'
matplotlib.rcParams['hatch.linewidth'] = 0.6
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from window_engine import ak_cells
from fig_window import leg_cells

INK, INK2 = '#0b0b0b', '#52514e'
BLUE_FILL, BLUE2, GREY_FILL = '#cde2fb', '#a9cbf3', '#e6e5e1'
ATOM = '#eb6834'
FOLD = '#d3e8cc'
CONT = '#ddd0ea'
ROOMS = ['#f1f0ec', '#e2e1dc']
K = 1
TH0 = Fr(5, 17)
H = Fr(1, 2)


def geom(G):
    xi = 1 / (2 * G)
    B = (K + 2) ** 2 * G
    Gj = {j: (2 * j + 1) * G for j in range(K + 2)}
    Sig = {j: sum(Gj[i] for i in range(j + 1, K + 2)) for j in range(K + 2)}
    blocks = [(Sig[j], Sig[j] + Gj[j], j) for j in range(K + 1, -1, -1)]
    assert blocks[0][0] == 0 and blocks[-1][1] == B and all(a[1] == b[0] for a, b in zip(blocks, blocks[1:]))
    assert (Sig[0], Sig[0] + Gj[0]) == (B - G, B)
    lo = H - (K + 2) * G
    c = (K + 2) * (K + 3) - 1
    strip = 'bottom' if c < xi < c + 1 else 'middle' if (K + 2) ** 2 <= xi <= c else 'upper'
    # the two coincidences that bound the strips
    assert (lo > B - G) == (xi > c) and (B < H) == (xi > (K + 2) ** 2)
    assert {'bottom': B < H and lo > B - G, 'middle': B <= H and lo <= B - G, 'upper': B > H}[strip]
    I0 = (lo, min(B, 1 - B))
    chart = lambda v: B - G * v                       # v -> u
    cells = [(chart(b), chart(a), k) for a, b, k in ak_cells(xi - int(xi))]
    atom = [(a, b) for a, b, k in cells if k != 'c']
    assert len(atom) == 1
    return dict(G=G, xi=xi, B=B, blocks=blocks, lo=lo, I0=I0, strip=strip, cells=cells, atom=atom[0], c=c)


def check(g):
    G, B, lo = g['G'], g['B'], g['lo']
    ua, ub = g['atom']
    if g['strip'] == 'bottom':
        assert B - G <= g['I0'][0] and g['I0'][1] == B
        assert ((B - g['I0'][1]) / G, (B - g['I0'][0]) / G) == (0, 1 - TH0)
        assert lo in [a for a, b, k in g['cells']]                     # window edge = a cell end
        assert ub <= lo                                                # atom outside W(theta_0)
        cells = leg_cells(G)
        assert all(lv is not None and max(lv) <= K + 2 for _, _, lv in cells), 'bottom point not staying-finite'
        assert len(cells) == K + (3 + 3 + 2) // 2, len(cells)
        return '%d cells, all close at levels <= %d' % (len(cells), K + 2)
    if g['strip'] == 'middle':
        assert B - G <= ua < ub <= B and g['I0'][0] < ua and ub <= g['I0'][1] and lo <= ua and ub <= 1 - B
        s_atom = (2 * ua + 2 * B - 1, 2 * ub + 2 * B - 1)               # s = 2u + 2B - 1 = 4B - 1 - 2Gv
        open_ = [(a, b) for a, b, lv in leg_cells(G) if lv is None]
        assert s_atom in open_, (open_, s_atom)
        tops = {iv: max_level(G, (iv[0] + iv[1]) / 2) for iv in open_}
        assert tops[s_atom] <= K + 2, tops                              # never folds AND never climbs
        assert all(t > K + 2 for iv, t in tops.items() if iv != s_atom), tops   # the others climb (not the proof's)
        return ('non-closing launches %s; the atom image s in (%s, %s) stays at levels <= %d, the other(s) climb to '
                'level %s' % ([(str(a), str(b)) for a, b in open_], s_atom[0], s_atom[1], K + 2,
                              [t for iv, t in tops.items() if iv != s_atom]))
    assert B > H and 1 - B < B - G
    return 'block 0 inside the continuation zone (%s, %s]' % (1 - B, B)


def max_level(G, s, cap=20000):
    """max |level| of the T_G orbit of the launch s over cap steps (it is not expected to fold)."""
    import math
    mu, y, top = 0, s / 2, 0
    for _ in range(cap):
        m2 = mu + (1 if y > 0 else -1)
        y = 2 * (y - m2 * G - math.floor(y - m2 * G + H)) - y
        mu = m2
        top = max(top, abs(mu))
    return top


def bar(ax, a, b, y, h, **kw):
    a, b = float(a), float(b)
    ax.add_patch(Rectangle((a, y), b - a, h, **kw))


def draw(ax, g, title):
    B, G, lo = g['B'], g['G'], g['lo']
    h = 0.42
    # row 1: rooms
    y1 = 2.2
    for a, b, j in g['blocks']:
        bar(ax, a, b, y1, h, fc=(BLUE_FILL if j == 0 else ROOMS[j % 2]), ec=INK2, lw=0.5)
        ax.text(float(a + b) / 2, y1 + h / 2, 'room %d' % j if j else '0', ha='center', va='center', fontsize=7.5,
                color=INK)
    ax.text(-0.012, y1 + h / 2, 'blocks', ha='right', va='center', fontsize=8, color=INK2)
    # row 2: launch phases u of the launches above s_K
    y2 = 1.55
    bar(ax, g['I0'][0], g['I0'][1], y2, h, fc=BLUE2, ec=INK2, lw=0.5)
    ax.text(float(g['I0'][0] + g['I0'][1]) / 2, y2 + h / 2, '$I_0$', ha='center', va='center', fontsize=8.5)
    if B < 1 - B:
        bar(ax, B, 1 - B, y2, h, fc=FOLD, ec=INK2, lw=0.5)
        if 1 - 2 * B > Fr(1, 10):
            ax.text(float(B + 1 - B) / 2, y2 + h / 2, 'folds at once', ha='center', va='center', fontsize=7.5)
        else:                                                    # narrow box: label to its right
            ax.text(float(1 - B) + 0.008, y2 + h / 2, 'folds at once', ha='left', va='center', fontsize=7.5)
    ax.text(-0.012, y2 + h / 2, 'launch $u$', ha='right', va='center', fontsize=8, color=INK2)
    # row 3: landings v = Phi(u)
    y3 = 0.9
    bar(ax, 0, lo, y3, h, fc='white', ec=ATOM, lw=0.5, hatch='\\\\\\\\')
    ax.text(float(lo) / 2, y3 + h / 2, 'climbs', ha='center', va='center', fontsize=7.5,
            bbox=dict(fc='white', ec='none', pad=0.6))
    bar(ax, lo, 1 - B, y3, h, fc=FOLD, ec=INK2, lw=0.5)
    ax.text(float(lo + 1 - B) / 2, y3 + h / 2, 'folds', ha='center', va='center', fontsize=7.5)
    if B > 1 - B:
        bar(ax, 1 - B, B, y3, h, fc=CONT, ec=INK2, lw=0.5)
        ax.text(float(1 - B + B) / 2, y3 + h / 2, 'from $1 - v$', ha='center', va='center', fontsize=7.5)
    ax.text(-0.012, y3 + h / 2, r'landing $v$', ha='right', va='center', fontsize=8, color=INK2)
    # guide lines and the u-axis labels
    marks = [(lo, r'$\frac{1}{2} - 3G$'), (1 - B, '$1 - B$'), (B, '$B$')]
    for v, lab in marks:
        ax.plot([float(v)] * 2, [y3 - 0.05, y1 + h + 0.05], color=INK2, lw=0.45, ls=(0, (2, 2)), zorder=0)
    labs = sorted(marks, key=lambda t: t[0])
    for i, (v, lab) in enumerate(labs):  # s1091 main thread: close neighbours are pushed apart (left one right-aligned)
        ha = 'center'
        if i + 1 < len(labs) and float(labs[i + 1][0] - v) < 0.07:
            ha = 'right'
        elif i > 0 and float(v - labs[i - 1][0]) < 0.07:
            ha = 'left'
        ax.text(float(v), y1 + h + 0.08, lab, ha=ha, va='bottom', fontsize=8)
    # zoom of room 0's block in the chart
    Z0, Z1 = 0.08, 0.60
    zx = lambda u: Z0 + (Z1 - Z0) * float((u - (B - G)) / G)
    yz = -0.25
    for a, b, k in g['cells']:
        col = ATOM if k != 'c' else (BLUE_FILL if (b - a) / G == 2 * TH0 else GREY_FILL)
        ax.add_patch(Rectangle((zx(a), yz), zx(b) - zx(a), 0.34, fc=col, ec='white', lw=1.0))
        if k != 'c':
            ax.text((zx(a) + zx(b)) / 2, yz + 0.40, 'atom', ha='center', va='bottom', fontsize=7.5, color=INK)
    ax.plot([float(B - G)] * 2, [y3 - 0.02, y1 + h], color=INK2, lw=0.45, ls=(0, (1, 1.5)), zorder=0)
    ax.plot([float(B - G), Z0], [y3 - 0.02, yz + 0.36], color=INK2, lw=0.45)
    ax.plot([float(B), Z1], [y3 - 0.02, yz + 0.36], color=INK2, lw=0.45)
    # on the zoom: I_0 and W(theta_0) (bottom); edge of the fold zone
    yb = yz - 0.12
    if g['strip'] == 'bottom':
        ax.plot([zx(lo), zx(B)], [yb, yb], color=INK, lw=1.6, solid_capstyle='butt')
        ax.text(zx(B) + 0.01, yb, r'$I_0 = W(\theta_0)$', ha='left', va='center', fontsize=8)
        ax.add_patch(Rectangle((zx(B - G), yb - 0.04), zx(lo) - zx(B - G), 0.08, fc='white', ec=ATOM, lw=0.5,
                               hatch='\\\\\\\\'))
    elif g['strip'] == 'middle':
        ax.plot([zx(B - G), zx(B)], [yb, yb], color=INK, lw=1.6, solid_capstyle='butt')
        ax.text(zx(B) + 0.01, yb, r'$\subset I_0 \cap$ fold zone', ha='left', va='center', fontsize=8)
    else:
        ax.plot([zx(B - G), zx(B)], [yb, yb], color='#7a5a9a', lw=1.6, solid_capstyle='butt')
        ax.text(zx(B) + 0.01, yb, r'$\subset (1 - B, B]$', ha='left', va='center', fontsize=8)
    for v, lab in ((0, '$v = 0$'), (1, '$1$'), (1 - TH0, r'$1 - \theta_0$')):
        ax.plot([zx(B - G * v)] * 2, [yz - 0.02, yz + 0.36], color=INK, lw=(1.0 if v == 1 - TH0 else 0.5))
        ax.text(zx(B - G * v), yz - 0.22, lab, ha='center', va='top', fontsize=7.5, color=INK2)
    ax.text(Z0 - 0.012, yz + 0.17, r'$A(\theta_0)$ on $[B - G, B]$', ha='right', va='center', fontsize=8, color=INK2)
    ax.set_title(title, loc='left', fontsize=9)
    ax.set_xlim(-0.16, 0.66)
    ax.set_ylim(-0.75, 3.15)
    ax.axis('off')


def main():
    pts = [(Fr(17, 384), 'bottom strip, $G = \\frac{17}{384}$, $\\xi = [11; 3, 2, 2]$: $I_0$ in room 0\'s block'),
           (Fr(17, 316), 'middle strip, $G = \\frac{17}{316}$, $\\xi = 9 + \\frac{5}{17}$: block in $I_0$, atom inside'),
           (Fr(17, 248), 'upper strip, $G = \\frac{17}{248}$, $\\xi = 7 + \\frac{5}{17}$: $B > \\frac{1}{2}$')]
    fig, axes = plt.subplots(3, 1, figsize=(5.4, 5.2))
    for (G, title), ax, want in zip(pts, axes, ('bottom', 'middle', 'upper')):
        g = geom(G)
        assert g['strip'] == want and g['xi'] - int(g['xi']) == TH0 and G.denominator % 4 == 0
        msg = check(g)
        print(f"{want}: G = {G}, xi = {g['xi']}, B = {g['B']}, 1/2-3G = {g['lo']}, 1-B = {1 - g['B']}, I0 = "
              f"({g['I0'][0]}, {g['I0'][1]}), atom u = ({g['atom'][0]}, {g['atom'][1]}); {msg}")
        draw(ax, g, title)
    fig.tight_layout(h_pad=0.6)
    for ext in ('pdf', 'png'):
        fig.savefig('figs/fig_uaxis.' + ext, dpi=200, bbox_inches='tight')
    print('wrote figs/fig_uaxis.{pdf,png}\nALL_OK')


if __name__ == '__main__':
    main()
