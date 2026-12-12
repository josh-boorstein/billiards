"""[Deposit] Figure 7 of III (fig_block.pdf): one block of the renormalization, theta = [0; c_1, c_2 + theta''], with its asserts (the stage
maps of Lemma A.3 on one theta per terminal case and, against T_G, the closing hits and the climbing intervals of (T)). Paper III:
"The limit map of perpendicular beams in right triangles III: one continued-fraction rule for the staying finite points on the
bottom strip of every scale". Research name: probes/s1091_figsB_block.py, copied verbatim except imports (deposit names), paths
(data/ and figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1091 (queue s1090-d, referee A on (B) R19 (c)) — block diagram of the renormalization step theta -> theta'' (Prop. prop:renorm,
App. app:TG Lemma lem:charts), with the parameter t and the window type at each stage. A FIGURE, no claim.

Stages (lem:charts; labelled windows L, L* of sec "Labelled windows"; chart of L(Theta(t)) is v = 2(1 - s)/(2 + t), of L*(th)
is v = 1 - th + th s):
  L(Theta(t)), t = vartheta                [window W]
    (a) x c_1: emit the rung s in (1 - t, 1) (one cell, labelled fold); t -> t/(1 - t); s = (1 - t) s_1
  L(Theta(t)), t = c_2 + vartheta''        [W]      on s in (0, zeta), s = zeta s_1, zeta = 1 - c_1 vartheta
    (b) flip (D) if t >= 2 (same s_1)
  L*(2/(2 + t)), t = c_2 + vartheta''      [W^c]
    (c) x floor(c_2/4): t -> t - 4, emits nothing (the rung lies in W)
  L*(2/(2 + t)), t = rho + vartheta''      [W^c]
    terminal (Prop. prop:renorm (S), (T)): rho = 0, vartheta'' > 0: (d) flip back to L(Theta(vartheta'')) = the leg of G'' (S);
    rho = 0, vartheta'' = 0: L*(1), no start returns; rho = 1: (d) to L(Theta(1 + vartheta'')), one cell s_1 < 1 - vartheta'',
    the rest climbs (if c_2 = 1 straight from the second box, no flip); rho = 2, 3: s_1 < 2 - (rho + vartheta'')/2 climbs.
A worked example runs down the right margin: vartheta = 13/29 = [0; 2, 4, 2, 1] (G = 45/116, the point of fig:selfsim).

ASSERTS (each fires if the diagram were wrong), exact Fractions:
  - for one vartheta per terminal (13/29; 4/9 = [0; 2, 4]; 11/24 = [0; 2, 5, 2]; 3/8 = [0; 2, 1, 2]; 5/12 = [0; 2, 2, 2];
    7/16 = [0; 2, 3, 2]) the stage maps of lem:charts, applied literally, give: c_1 steps (a), t_{c_1} = c_2 + vartheta'',
    prod (1 - t_k) = zeta; (b) 1 - Theta(t) = 2/(2 + t); each (c) step is Ralston's (R2) theta -> theta/(1 - 2 theta) on
    th = 2/(2 + t), equals 2/(2 + (t - 4)), with the rung [0, 2 th) inside W(th) (emits nothing); floor(c_2/4) of them; the end
    parameter is rho + vartheta''; (d) 1 - 2/(2 + t) = Theta(t);
  - against T_G ITSELF (exact orbits, one launch per lattice interval of width 2/q inside the claimed range): the rungs
    (1 - (i+1) vartheta, 1 - i vartheta) close at hit 4i + 2 without climbing; rho = 1: (0, (1 - vartheta'') zeta) closes at hit
    2 c_1 (c_2 + 1) + 2, and ((1 - vartheta'') zeta, zeta) climbs; rho = 2: (0, (1 - vartheta''/2) zeta) climbs; rho = 3:
    (0, (1 - vartheta'') zeta / 2) climbs; rho = 0, vartheta'' = 0: nothing in (0, zeta) closes or climbs within the cap.
Output probes/figs/s1091_B_block.{pdf,png}. Not copied into tex/.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import math
from fractions import Fraction as Fr

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.size'] = 8.5
matplotlib.rcParams['mathtext.fontset'] = 'stix'
matplotlib.rcParams['font.family'] = 'STIXGeneral'
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

INK, INK2 = '#0b0b0b', '#52514e'
WFILL, WCFILL, TFILL = '#cde2fb', '#f6dccb', '#eeeeea'
H = Fr(1, 2)


def cf2(th):
    """vartheta = [0; c_1, c_2 + vartheta''] with 0 <= vartheta'' < 1 (vartheta = 1/a: c_1 = a - 1, c_2 = 1)."""
    x = 1 / th
    c1 = math.floor(x)
    r = x - c1
    if r == 0:
        return c1 - 1, 1, Fr(0)
    y = 1 / r
    c2 = math.floor(y)
    return c1, c2, y - c2


def Theta(t):
    return t / (2 + t)


def chain(th):
    """Apply lem:charts literally; return the list of stages and assert each identity."""
    c1, c2, t2 = cf2(th)
    rho = c2 % 4
    zeta = 1 - c1 * th
    st = [('L', th)]
    t, prod, na = th, Fr(1), 0
    while t < 1:                                                    # (a)
        assert Theta(t) < Fr(1, 3)
        assert Theta(t) / (1 - 2 * Theta(t)) == Theta(t / (1 - t))  # Ralston (R2) in the chart parameter
        prod *= 1 - t
        t = t / (1 - t)
        na += 1
        st.append(('L', t))
    assert na == c1 and t == c2 + t2 and prod == zeta, (th, na, t, prod)
    if t < 2:                                                       # c_2 = 1: no flip
        assert c2 == 1
        return st, (c1, c2, t2, rho, zeta)
    tt = 2 / (2 + t)                                                # (b)
    assert 1 - Theta(t) == tt
    st.append(('L*', t))
    nc = 0
    while t >= 4:                                                   # (c)
        tt = 2 / (2 + t)
        assert 2 * tt <= 1 - tt                                     # the rung lies in W: emits nothing
        assert tt / (1 - 2 * tt) == 2 / (t - 2) == 2 / (2 + (t - 4))
        t -= 4
        nc += 1
        st.append(('L*', t))
    assert nc == c2 // 4 and t == rho + t2, (th, nc, t)
    if t < 2:                                                       # (d)
        assert 1 - 2 / (2 + t) == Theta(t)
        st.append(('L', t))
    return st, (c1, c2, t2, rho, zeta)


def fate(G, s, cap=20000):
    """('close', l) if the T_G orbit of launch s folds without leaving |mu| <= 1, ('climb', n) if it reaches |mu| = 2,
    ('open', cap) otherwise."""
    mu, y = 0, s / 2
    for n in range(cap):
        sg = 1 if y > 0 else -1
        m2 = mu + sg
        y2 = 2 * (y - m2 * G - math.floor(y - m2 * G + H)) - y
        if (m2, y2) == (-mu - sg, y):
            return 'close', n + 1
        mu, y = m2, y2
        if abs(mu) >= 2:
            return 'climb', n
    return 'open', cap


def launches(G, a, b):
    q = G.denominator
    return [Fr(2 * i + 1, q) for i in range(q // 2) if a <= Fr(2 * i, q) and Fr(2 * i + 2, q) <= b]


def check_tg(th, info):
    c1, c2, t2, rho, zeta = info
    G = H - th / 4
    out = []
    for i in range(c1):
        L = launches(G, 1 - (i + 1) * th, 1 - i * th)
        assert L and all(fate(G, s) == ('close', 4 * i + 2) for s in L), (th, i)
    if rho == 1:
        L1 = launches(G, 0, (1 - t2) * zeta)
        assert L1 and all(fate(G, s) == ('close', 2 * c1 * (c2 + 1) + 2) for s in L1), th
        L2 = launches(G, (1 - t2) * zeta, zeta)
        assert all(fate(G, s)[0] == 'climb' for s in L2), th
        out.append('rho = 1: %d launches close at hit %d, %d climb' % (len(L1), 2 * c1 * (c2 + 1) + 2, len(L2)))
    elif rho in (2, 3):
        hi = (1 - t2 / 2) * zeta if rho == 2 else (1 - t2) * zeta / 2
        L = launches(G, 0, hi)
        assert L and all(fate(G, s)[0] == 'climb' for s in L), th
        out.append('rho = %d: %d launches below %s climb' % (rho, len(L), hi))
    elif t2 == 0:
        L = launches(G, 0, zeta)
        assert L and all(fate(G, s)[0] == 'open' for s in L), th
        out.append('rho = 0, vartheta\'\' = 0: %d launches neither close nor climb' % len(L))
    return 'G = %s: %d rungs ok; ' % (G, c1) + '; '.join(out)


def box(ax, x, y, w, h, text, fc, sub=None):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle='round,pad=0.012,rounding_size=0.02', fc=fc,
                                ec=INK2, lw=0.6))
    ax.text(x, y + (0.012 if sub else 0), text, ha='center', va='center', fontsize=8.5)
    if sub:
        ax.text(x, y - 0.028, sub, ha='center', va='center', fontsize=7.5, color=INK2)


def arrow(ax, p, q, text=None, side='right', rad=0.0, dx=0.012):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle='-|>', mutation_scale=8, lw=0.7, color=INK,
                                 connectionstyle='arc3,rad=%g' % rad, shrinkA=1, shrinkB=1))
    if text:
        xm, ym = (p[0] + q[0]) / 2, (p[1] + q[1]) / 2
        ax.text(xm + (dx if side == 'right' else -dx), ym, text, ha='left' if side == 'right' else 'right',
                va='center', fontsize=7.8)


def loop(ax, x, y, h, text):
    ax.add_patch(FancyArrowPatch((x + 0.004, y - h * 0.32), (x + 0.004, y + h * 0.32), arrowstyle='-|>', mutation_scale=8,
                                 lw=0.7, color=INK, connectionstyle='arc3,rad=1.4', shrinkA=0, shrinkB=0))
    ax.text(x + 0.06, y, text, ha='left', va='center', fontsize=7.8)


def main():
    examples = [Fr(13, 29), Fr(4, 9), Fr(11, 24), Fr(3, 8), Fr(5, 12), Fr(7, 16)]
    want = [(2, 4, Fr(1, 3)), (2, 4, Fr(0)), (2, 5, Fr(1, 2)), (2, 1, Fr(1, 2)), (2, 2, Fr(1, 2)), (2, 3, Fr(1, 2))]
    for th, w in zip(examples, want):
        st, info = chain(th)
        assert info[:3] == w, (th, info)
        print('vartheta = %s: c_1, c_2, vartheta\'\' = %s, %s, %s; stages %s' % (
            th, info[0], info[1], info[2], [(k, str(t)) for k, t in st]))
        print('   ', check_tg(th, info))
    ex, _ = chain(Fr(13, 29))
    assert [str(t) for _, t in ex] == ['13/29', '13/16', '13/3', '13/3', '1/3', '1/3']

    fig, ax = plt.subplots(figsize=(6.3, 5.2))
    W, Hb, X = 0.36, 0.085, 0.30
    ys = [0.93, 0.70, 0.50, 0.30]
    box(ax, X, ys[0], W, Hb, r'$\mathsf{L}(\Theta(t))$, window $W$', WFILL, r'$t = \vartheta$')
    box(ax, X, ys[1], W, Hb, r'$\mathsf{L}(\Theta(t))$, window $W$', WFILL,
        r"$t = c_2 + \vartheta''$, on $s \in (0, \zeta)$, $s = \zeta s_1$")
    box(ax, X, ys[2], W, Hb, r'$\mathsf{L}^*(2/(2 + t))$, window $W^c$', WCFILL, r"$t = c_2 + \vartheta''$")
    box(ax, X, ys[3], W, Hb, r'$\mathsf{L}^*(2/(2 + t))$, window $W^c$', WCFILL, r"$t = \rho + \vartheta''$")
    # (a) loop on box 1, then down
    loop(ax, X + W / 2, ys[0], Hb, r'(a) $\times c_1$: emit the rung $s \in (1 - t, 1)$, a cell;'
                                   '\n' r'$t \mapsto t/(1 - t)$, $s = (1 - t)s_1$')
    arrow(ax, (X, ys[0] - Hb / 2 - 0.012), (X, ys[1] + Hb / 2 + 0.012), r"after $c_1$ steps: $t = c_2 + \vartheta'' \geq 1$")
    arrow(ax, (X, ys[1] - Hb / 2 - 0.012), (X, ys[2] + Hb / 2 + 0.012), r'(b) flip (D), if $c_2 \geq 2$')
    loop(ax, X + W / 2, ys[2], Hb, r'(c) $\times \lfloor c_2/4 \rfloor$: $t \mapsto t - 4$, emits nothing')
    arrow(ax, (X, ys[2] - Hb / 2 - 0.012), (X, ys[3] + Hb / 2 + 0.012), r'$\rho \equiv c_2$ (mod 4)')
    # terminals (rho = 1 first, so that the c_2 = 1 bypass runs down the left margin)
    yt, wt, ht = 0.075, 0.235, 0.15
    xs = [0.125, 0.375, 0.625, 0.875]
    terms = [(r"$\rho = 1$", [r"(d): $\mathsf{L}(\Theta(1 + \vartheta''))$;", r"one cell $s_1 < 1 - \vartheta''$,",
                              r"the rest climbs: (T)"]),
             (r"$\rho = 0$, $\vartheta'' > 0$", [r"(d) flip back:", r"$\mathsf{L}(\Theta(\vartheta''))$ = the leg",
                                                r"of $G''$ at $s'' = s_1$: (S)"]),
             (r"$\rho = 0$, $\vartheta'' = 0$", [r"$\mathsf{L}^*(1)$: no start", r"returns: (T)"]),
             (r"$\rho = 2, 3$", [r"$s_1 < 2 - (\rho + \vartheta'')/2$", r"climbs: (T)"])]
    for x, (head, body) in zip(xs, terms):
        ax.add_patch(FancyBboxPatch((x - wt / 2, yt - ht / 2), wt, ht, boxstyle='round,pad=0.01,rounding_size=0.02',
                                    fc=TFILL, ec=INK2, lw=0.6))
        ax.text(x, yt + ht / 2 - 0.022, head, ha='center', va='center', fontsize=8.2)
        for k, line in enumerate(body):
            ax.text(x, yt + ht / 2 - 0.058 - 0.033 * k, line, ha='center', va='center', fontsize=7.6)
        if x != xs[0]:
            ax.add_patch(FancyArrowPatch((X, ys[3] - Hb / 2 - 0.012), (x, yt + ht / 2 + 0.008), arrowstyle='-|>',
                                         mutation_scale=7, lw=0.6, color=INK, shrinkA=0, shrinkB=0))
    ax.add_patch(FancyArrowPatch((X, ys[3] - Hb / 2 - 0.012), (xs[0] + 0.03, yt + ht / 2 + 0.008), arrowstyle='-|>',
                                 mutation_scale=7, lw=0.6, color=INK, shrinkA=0, shrinkB=0))
    # c_2 = 1 bypass from box 2 straight down the left margin to the rho = 1 terminal
    xb = 0.035
    ax.plot([X - W / 2, xb, xb], [ys[1], ys[1], yt + ht / 2 + 0.02], color=INK2, lw=0.6, ls=(0, (3, 2)))
    ax.add_patch(FancyArrowPatch((xb, yt + ht / 2 + 0.03), (xb, yt + ht / 2 + 0.008), arrowstyle='-|>',
                                 mutation_scale=7, lw=0.6, color=INK2, shrinkA=0, shrinkB=0))
    ax.text(xb + 0.008, (ys[1] + ys[2]) / 2, r'$c_2 = 1$' '\n' r'(no flip)', ha='left', va='center', fontsize=7.6,
            color=INK2)
    # worked example
    exs = [r'$t = \frac{13}{29}$', r'$t = \frac{13}{3}$, $\zeta = \frac{3}{29}$', r'$\tilde\theta = \frac{6}{19}$',
           r'$t = \frac{1}{3}$, $\tilde\theta = \frac{6}{7}$']
    for y, s in zip(ys, exs):
        ax.text(0.995, y, s, ha='right', va='center', fontsize=7.8, color=INK2)
    ax.text(0.995, 0.995, r'$\vartheta = \frac{13}{29} = [0; 2, 4, 2, 1]$:', ha='right', va='center', fontsize=7.8,
            color=INK2)
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.03, 1.02)
    ax.axis('off')
    for ext in ('pdf', 'png'):
        fig.savefig('figs/fig_block.' + ext, dpi=200, bbox_inches='tight')
    print('wrote figs/fig_block.{pdf,png}\nALL_OK')


if __name__ == '__main__':
    main()
