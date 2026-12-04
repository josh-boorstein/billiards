"""[Deposit] Figure 1 (Theorem 2 on the axis xi = 1/(2G)). Paper: "The limit map of perpendicular beams in right triangles: rooms, scales and finite points". Research name: probes/s1007_fig_scales.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under tg_limit_map/) and this paragraph. The figure is written to figs/fig0.{pdf,png} (the paper's file name fig0.pdf) instead of being copied into the paper's source tree. A figure; it asserts no claim beyond the tick count it prints. Run through run_all.py.

s1007 — §1 figure of paper 2 (tex/beam2): the map of Theorem B on the axis xi = 1/(2G). A FIGURE, no claim.

One row per scale K = -1..3, xi in ((K+1)(K+2), (K+2)(K+3)) (K = -1: xi > 1/2, as G < 1). Each row is drawn piecewise
linearly: [left end, c_K] -> [0, X0], bottom strip [c_K, c_K + 1] -> [X0, 1], so every bottom strip has the same width and
the class ticks (which depend only on theta = xi - c_K) line up from row to row — the point of Theorem B.

Contents (each item is a statement of the paper, cited in the caption):
  * bottom strip ticks: xi = [c_K; a_1, ..., a_n], n odd, a_1 odd, a_2..a_n even, last digit >= 2 (Thm B(1), eq:rule);
    exact Fractions, theta's denominator <= DEN; tick height by n (1, 3, 5).
  * middle strip [(K+2)^2, c_K], K >= 0: no finite point all of whose cells stay at scale K (Thm B(3), thm:empty (i)).
  * xi in (3, 4) (G in (1/8, 1/6)): no finite point all of whose cells stay at scale 0 (thm:empty (ii)). Grey, as the middle
    strips (s1054: was hatched "no rational one" -- stale since every finite point is rational, T_G I Theorem 4).
  * xi in (1/2, 1) (G > 1/2): no finite point at all (T_G I Theorem 4, prop:above). Hatched.
  * unclassified: the door (2, 3) and the upper strips ((K+1)(K+2), (K+2)^2), K >= 1. White.
  * F: corners xi = J(J+1) (cor:Flimits), at the right end of row K = J - 2. ST: xi = [1; 2j - 1], j >= 2 (sec:ST).
Output probes/figs/s1007_fig0.{pdf,png}, copied to tex/beam2/fig0.pdf. TrueType fonts (Hexagon).
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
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
from matplotlib.patches import Rectangle

DEN = 70           # max denominator of theta for the ticks
X0 = 0.52          # where the bottom strip starts in each row
INK, INK2 = '#0b0b0b', '#52514e'
BLUE_FILL, ORANGE = '#cde2fb', '#eb6834'
GREY = '#bdbcb8'


def cf_val(digs):
    v = Fr(digs[-1])
    for a in reversed(digs[:-1]):
        v = a + 1 / v
    return v


def class_thetas():
    """theta = 1/[a_1; ..., a_n] with the parity rule; returns {theta: n}."""
    out = {}
    def rec(digs):
        n = len(digs)
        if n % 2 == 1 and digs[-1] >= 2:
            th = 1 / cf_val(digs)
            if th.denominator <= DEN and (th not in out or out[th] > n):
                out[th] = n
        if n >= 5:
            return
        nxt = range(2, DEN + 1, 2)
        for a in nxt:
            d = digs + [a]
            # prune: theta's denominator only grows with more digits
            if (1 / cf_val(d)).denominator > DEN and a > 2:
                break
            rec(d)
    for a1 in range(1, DEN + 1, 2):
        rec([a1])
    return out


def row_map(K):
    L = Fr(1, 2) if K == -1 else Fr((K + 1) * (K + 2))
    c = (K + 2) * (K + 3) - 1
    def x(xi):
        xi = Fr(xi)
        return float(X0 * (xi - L) / (c - L)) if xi <= c else float(X0 + (1 - X0) * (xi - c))
    return L, c, x


def main():
    th = class_thetas()
    fig, ax = plt.subplots(figsize=(5.0, 3.6))
    H, GAP = 0.42, 0.74                    # strip height, row pitch
    Ks = [-1, 0, 1, 2, 3]
    for r, K in enumerate(Ks):
        y0 = (len(Ks) - 1 - r) * (H + GAP)
        L, c, x = row_map(K)
        R = c + 1
        def band(a, b, **kw):
            ax.add_patch(Rectangle((x(a), y0), x(b) - x(a), H, lw=0, **kw))
        # regions
        band(c, R, fc=BLUE_FILL)
        if K == -1:
            band(L, c, fc='white', hatch='////', ec=GREY)
        elif K == 0:
            band(2, 3, fc='white')
            band(3, c, fc=GREY)
        else:
            band(L, (K + 2) ** 2, fc='white')
            band((K + 2) ** 2, c, fc=GREY)
        ax.add_patch(Rectangle((0, y0), 1, H, fill=False, ec=INK2, lw=0.6))
        # class ticks
        hgt = {1: 1.0, 3: 0.62, 5: 0.36}
        for t, n in th.items():
            xx = x(c + t)
            ax.plot([xx, xx], [y0, y0 + H * hgt[n]], color=INK, lw=0.45, solid_capstyle='butt')
        # ST on row -1
        if K == -1:
            for j in range(2, 9):
                ax.plot(x(1 + Fr(1, 2 * j - 1)), y0 + H + 0.09, 'o', ms=3.2, mfc='white', mec=ORANGE, mew=0.9,
                        clip_on=False)
            ax.text(x(1 + Fr(1, 3)) + 0.012, y0 + H + 0.09, 'ST', color=INK, va='center', ha='left', fontsize=8.5)
        # F corner at the right end (xi = J(J+1), J = K + 2)
        J = K + 2
        ax.plot(1.0, y0 + H + 0.09, 'v', ms=4.2, color=ORANGE, clip_on=False)
        ax.text(1.012, y0 + H + 0.09, r'F$_{%d}$' % J, va='center', ha='left', fontsize=8.5)
        # row label and xi labels
        ax.text(-0.015, y0 + H / 2, r'$K = %d$' % K, ha='right', va='center')
        if K == -1:
            labs = [(L, r'$\frac{1}{2}$'), (c, '$1$'), (R, '$2$')]
        elif K == 0:
            labs = [(L, '$2$'), (3, '$3$'), (4, '$4$'), (c, '$5$'), (R, '$6$')]
        else:
            labs = [(L, '$%d$' % L), ((K + 2) ** 2, '$%d$' % (K + 2) ** 2), (c, '$%d$' % c), (R, '$%d$' % R)]
        for v, s in labs:
            ax.text(x(v), y0 - 0.05, s, ha='center', va='top', fontsize=8.5, color=INK2)
        g_lo, g_hi = Fr(1, 2 * R), (Fr(1) if K == -1 else Fr(1, 2 * L))
        ax.text(1.075, y0 + H / 2, r'$%s < G < %s$' % (frac_tex(g_lo), frac_tex(g_hi)), ha='left', va='center',
                fontsize=8.5, color=INK2)
    # legend (manual, below)
    yl = -0.60
    items = [(dict(fc=BLUE_FILL), 'bottom strip; ticks: the class', 0.0, yl),
             (dict(fc=GREY), r'no finite point; on $(\frac{1}{8}, \frac{1}{6})$ none staying', 0.6, yl),
             (dict(fc='white'), 'not classified', 0.0, yl - 0.26),
             (dict(fc='white', hatch='////', ec=GREY), r'no finite point ($G > \frac{1}{2}$)', 0.6, yl - 0.26)]
    for kw, txt, xl, yy in items:
        kw = dict(kw); kw.setdefault('lw', 0)
        ax.add_patch(Rectangle((xl, yy), 0.035, 0.16, **kw))
        ax.add_patch(Rectangle((xl, yy), 0.035, 0.16, fill=False, ec=INK2, lw=0.4))
        ax.text(xl + 0.045, yy + 0.08, txt, va='center', ha='left', fontsize=8.5)
    yl = yl - 0.26
    ax.text(0.5, (len(Ks) - 1) * (H + GAP) + H + 0.32, r'$\xi = 1/(2G)$ increasing $\rightarrow$', ha='center',
            va='bottom', fontsize=8.5, color=INK2)
    ax.set_xlim(-0.1, 1.25)
    ax.set_ylim(yl - 0.08, (len(Ks) - 1) * (H + GAP) + H + 0.45)
    ax.axis('off')
    for ext in ('pdf', 'png'):
        fig.savefig('figs/fig0.' + ext, dpi=200, bbox_inches='tight')
    print('ticks:', len(th), ' by n:', {n: sum(1 for v in th.values() if v == n) for n in (1, 3, 5)})
    print('wrote figs/fig0.{pdf,png}')


def frac_tex(f):
    return '%d' % f.numerator if f.denominator == 1 else r'\frac{%d}{%d}' % (f.numerator, f.denominator)


if __name__ == '__main__':
    main()
