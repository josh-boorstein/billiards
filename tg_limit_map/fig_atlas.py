"""[Deposit] Figure 1 of I (fig_atlas.pdf): the atlas near G* = 7/40, drawn exactly, with its asserts (tiling, integer sides, the four sections
at e* = the cells of Figure 2, the corners at the ends of the kinked cells). Paper I: "The limit map of perpendicular beams in
right triangles I: the integer atlas and the finite points". Research name: probes/s1091_figsA_atlas.py, copied verbatim except
imports (deposit names), paths (data/ and figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run
through run_all.py.

s1091 (queue s1090-d, referee A R14 (a), T_G I (A)): the ATLAS in the (e, s) panel around the finite point G* = 7/40 —
the polygons P_w of Lemma `lem:atlas` (Prop. 0(iii)) with closing hit ell <= Lmax, drawn EXACTLY (rational vertices), with
the vertical line e* = 2G* = 7/20.

OBJECT. engine/tg_atlas.py `atlas(e_lo, e_hi, s_lo, s_hi, Lmax)`: every cell of the T_G leg partition over a window of the
panel as an exact convex polygon (Fractions; splitting along p = 0 and the rounding lines of Def. `def:calc`); no float
decision anywhere. Two panels: (left) e in [1/4, 1/2] (G in [1/8, 1/4]), s in [0, 1], ell <= 26; (right) the zoom
e in [17/50, 9/25], s in [3/5, 1], ell <= 40. White = launches whose orbit has not closed by hit Lmax (the engine's 'cap'
pieces; NOT proved open). The four polygons whose sections at e* are the cells of fig:fp are coloured as there (orange =
kinked, blue = unkinked); every other closed polygon grey, labelled by its closing hit where it is large enough.
Source definitions: Lemma `lem:atlas` (P_w open convex, sides on s = Ae + C, A, C integers), Lemma `lem:slope` (A >= 0),
Thm `thm:alt` / the kink (Section `sec:finitegeom`): an end of a kinked cell is a VERTEX of its polygon (two tight lines of
different slopes), an end of an unkinked cell an interior point of one side.

ASSERTS (each would fire if the figure were wrong):
  (a) exact tiling: the polygon areas (closed + cap + tiny) sum to the window area exactly (tg_atlas.check), and 300 random
      points agree with the pointwise exact walk ell_point (0 mismatches), in both panels;
  (b) every side not on the window frame lies on a line s = A e + C with A, C integers and A >= 0; no vertical side inside;
  (c) the sections at e* of the closed polygons are exactly fig:fp's cells (0, 7/10), (7/10, 4/5), (4/5, 9/10), (9/10, 1) with
      closing hits 2, 18, 22, 26, and equal probes/s1021_finite_atlas.cells_at(7/40) (an independent 1-D engine);
  (d) (e*, 7/10), (e*, 4/5) are corners of P_18 and (e*, 9/10), (e*, 1) corners of P_26 (the kinked cells, kinks 20, 40),
      while (e*, 4/5), (e*, 9/10) are NOT corners of P_22 and (e*, 7/10) is not a corner of P_2 (unkinked);
  (e) the corner slopes at those four points are fig:fp's tight-line slopes (2, 22), (28, 48), (34, 74), (0, 40).
Not a measurement; a figure only, no claim registered.
Usage: python probes/s1091_figsA_atlas.py -> probes/figs/s1091_A_atlas.{pdf,png}   (NOT copied into tex/)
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
from matplotlib.patches import Polygon, Rectangle

from tg_atlas import atlas, area, crosses, check
from finite_atlas import cells_at

INK, INK2 = '#0b0b0b', '#52514e'
BLUE_FILL, BLUE2, ORANGE_FILL, GREY_FILL = '#cde2fb', '#a9cbf3', '#f6c3a9', '#e6e5e1'
GSTAR = Fr(7, 40)
ES = 2 * GSTAR
PANELS = [dict(e=(Fr(1, 4), Fr(1, 2)), s=(Fr(0), Fr(1)), L=26),
          dict(e=(Fr(17, 50), Fr(9, 25)), s=(Fr(3, 5), Fr(1)), L=40)]
FP = {2: BLUE2, 18: ORANGE_FILL, 22: BLUE2, 26: ORANGE_FILL}


def tex_fr(x):
    return '$%d$' % x if x.denominator == 1 else r'$\frac{%d}{%d}$' % (x.numerator, x.denominator)


def corners(poly):
    """vertices at which the two sides have different directions (collinear points dropped)."""
    out = []
    n = len(poly)
    for i in range(n):
        P, V, Q = poly[i - 1], poly[i], poly[(i + 1) % n]
        if (V[0] - P[0]) * (Q[1] - V[1]) - (V[1] - P[1]) * (Q[0] - V[0]) != 0:
            out.append(V)
    return out


def sides(poly):
    cs = corners(poly)
    return list(zip(cs, cs[1:] + cs[:1]))


def check_sides(cells, pan):
    (e0, e1), (s0, s1) = pan['e'], pan['s']
    nside = 0
    for c in cells:
        for P, Q in sides(c['poly']):
            if P[0] == Q[0]:
                assert P[0] in (e0, e1), ('vertical side inside', P, Q)                                         # (b)
                continue
            A = (Q[1] - P[1]) / (Q[0] - P[0])
            C = P[1] - A * P[0]
            if A == 0 and C in (s0, s1) and C not in (0, 1):
                continue                                                         # a window-frame side (s = 3/5)
            assert A.denominator == 1 and C.denominator == 1 and A >= 0, (P, Q, A, C)                         # (b)
            nside += 1
    return nside


def corner_slopes(poly, v):
    """slopes of the two sides at corner v."""
    cs = corners(poly)
    i = cs.index(v)
    out = []
    for W in (cs[i - 1], cs[(i + 1) % len(cs)]):
        out.append(None if W[0] == v[0] else (W[1] - v[1]) / (W[0] - v[0]))
    return out


def main():
    ref, st = cells_at(GSTAR, 4000)
    assert st == 'finite'
    ref = sorted((c['lo'], c['hi'], c['ell']) for c in ref)
    data = []
    for pan in PANELS:
        (e0, e1), (s0, s1), L = pan['e'], pan['s'], pan['L']
        C = atlas(e0, e1, s0, s1, Lmax=L)
        chk = check(C, e0, e1, s0, s1, npts=300, seed=1091)
        assert chk['area_ok'] and chk['mismatches'] == 0, chk                                                    # (a)
        closed = [c for c in C if c['kind'] == 'closed']
        nside = check_sides(C, pan)
        secs = sorted((crosses(c['poly'], ES) + (c['ell'],)) for c in closed if crosses(c['poly'], ES))
        want = [(max(lo, s0), hi, ell) for lo, hi, ell in ref if hi > s0]
        assert secs == want, (secs, want)                                                                        # (c)
        byell = {c['ell']: c for c in closed if crosses(c['poly'], ES)}
        if s0 == 0:
            assert (ES, Fr(7, 10)) not in corners(byell[2]['poly'])                                             # (d)
        cs18, cs22, cs26 = (corners(byell[k]['poly']) for k in (18, 22, 26))
        assert all((ES, s) in cs18 for s in (Fr(7, 10), Fr(4, 5))) and all((ES, s) in cs26 for s in (Fr(9, 10), Fr(1)))
        assert all((ES, s) not in cs22 for s in (Fr(4, 5), Fr(9, 10)))                                           # (d)
        sl = [sorted(corner_slopes(byell[18]['poly'], (ES, Fr(7, 10)))), sorted(corner_slopes(byell[18]['poly'], (ES, Fr(4, 5)))),
              sorted(corner_slopes(byell[26]['poly'], (ES, Fr(9, 10)))), sorted(corner_slopes(byell[26]['poly'], (ES, Fr(1))))]
        assert sl == [[2, 22], [28, 48], [34, 74], [0, 40]], sl                                                  # (e)
        frac_closed = sum(area(c['poly']) for c in closed) / ((e1 - e0) * (s1 - s0))
        print(f'panel e in [{e0}, {e1}], s in [{s0}, {s1}], ell <= {L}: {len(closed)} closed polygons, '
              f'{sum(1 for c in C if c["kind"] != "closed")} open pieces, closed area {float(frac_closed):.4f}, '
              f'{nside} interior sides all integer, check {chk}')
        data.append((pan, C, closed, frac_closed))

    fig, axes = plt.subplots(1, 2, figsize=(6.3, 3.4), gridspec_kw=dict(width_ratios=[1, 1.15], wspace=0.28))
    for ax, (pan, C, closed, _f) in zip(axes, data):
        (e0, e1), (s0, s1), L = pan['e'], pan['s'], pan['L']
        W, H = float(e1 - e0), float(s1 - s0)
        for c in closed:
            pts = [(float(a), float(b)) for a, b in c['poly']]
            col = FP[c['ell']] if crosses(c['poly'], ES) else GREY_FILL
            ax.add_patch(Polygon(pts, closed=True, fc=col, ec=INK, lw=0.35))
            # label by closing hit where the polygon is large enough on screen
            ar = float(area(c['poly'])) / (W * H)
            cx = sum(p[0] for p in pts) / len(pts)
            cy = sum(p[1] for p in pts) / len(pts)
            # s1093 referee B (A) B15: label only where the label fits across the polygon (no slivers)
            xs = [p0[0] + (cy - p0[1]) * (p1[0] - p0[0]) / (p1[1] - p0[1])
                  for p0, p1 in zip(pts, pts[1:] + pts[:1]) if (p0[1] - cy) * (p1[1] - cy) < 0]
            wide = len(xs) >= 2 and (max(xs) - min(xs)) / W > 0.045
            if ar > (0.0075 if s0 == 0 else 0.006) and wide:
                if c['ell'] == 2 and s0 > 0:
                    cx = float(e0) + 0.3 * W                                     # keep the label off the line e = e*
                ax.text(cx, cy, '%d' % c['ell'], ha='center', va='center', fontsize=7.5, color=INK)
        ax.axvline(float(ES), color=INK, lw=0.7, ls=(0, (3, 2)))
        ax.set_xlim(float(e0), float(e1))
        ax.set_ylim(float(s0), float(s1))
        ax.set_xlabel(r'$e = 2G$', labelpad=1)
        for sp in ('top', 'right'):
            ax.spines[sp].set_visible(False)
    a0, a1 = axes
    a0.set_xticks([0.25, 0.35, 0.5])
    a0.set_xticklabels([r'$\frac{1}{4}$', r'$e^*$', r'$\frac{1}{2}$'])
    a0.set_yticks([0, 0.5, 0.7, 1])
    a0.set_yticklabels(['$0$', r'$\frac{1}{2}$', r'$\frac{7}{10}$', '$1$'])
    a0.set_ylabel('$s$')
    z = PANELS[1]
    a0.add_patch(Rectangle((float(z['e'][0]), float(z['s'][0])), float(z['e'][1] - z['e'][0]), float(z['s'][1] - z['s'][0]),
                           fill=False, ec=INK, lw=0.8))
    a0.set_title(r'$\ell \leq %d$' % PANELS[0]['L'], fontsize=9)
    a1.set_title(r'$\ell \leq %d$' % PANELS[1]['L'], fontsize=9)
    a1.set_xticks([0.34, 0.35, 0.36])
    a1.set_xticklabels([r'$\frac{17}{50}$', r'$e^* = \frac{7}{20}$', r'$\frac{9}{25}$'])
    a1.set_yticks([0.6, 0.7, 0.8, 0.9, 1])
    a1.set_yticklabels([r'$\frac{3}{5}$', r'$\frac{7}{10}$', r'$\frac{4}{5}$', r'$\frac{9}{10}$', '$1$'])
    for ext in ('pdf', 'png'):
        fig.savefig('figs/fig_atlas.' + ext, dpi=200, bbox_inches='tight')
    print('wrote figs/fig_atlas.{pdf,png}')


if __name__ == '__main__':
    main()
