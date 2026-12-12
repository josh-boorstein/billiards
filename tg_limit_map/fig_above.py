"""[Deposit] Figure 3 of I (fig_above.pdf): the walk of Lemma 4.9 at G = 9/16, with its asserts (the arcs, the walk's closing hit = the exact
orbit at every launch k/1009, the four classes). Paper I: "The limit map of perpendicular beams in right triangles I: the integer
atlas and the finite points". Research name: probes/s1091_figsA_above.py, copied verbatim except imports (deposit names), paths
(data/ and figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1091 (queue s1090-d, referee A R14 (e), T_G I (A)): the walk over a rotation ABOVE 1/2 (Lemma `lem:above`, used in the
proof of Prop. `prop:above`) at G = 9/16: the circle R/2Z, read as [e - 1, e + 1), cut into A_0 = [e - 1, 3e - 3),
A_1 = [3e - 3, 2e - 1), A_2 = [2e - 1, e + 1); the rotation X -> X + beta, beta = 4 - 2e; the walk n_{j+1} - n_j = 0, +1, -1
on A_0, A_1, A_2, which closes at the first j with n_j = 0 and X_j in A_2 (at hit 2j + 2).

At G = 9/16: e = 9/8, beta = 7/4 (rotation of order 8 on R/2Z), A_0 = [1/8, 3/8), A_1 = [3/8, 5/4), A_2 = [5/4, 17/8).
Launches s in (e - 1, 1) = (1/8, 1) are starts (X_0 = s, n_0 = 0). Exact outcome: s in (1/8, 3/8) closes at hit 4, (3/8, 5/8)
at 8, (5/8, 7/8) at 12, and (7/8, 1) never closes — the open interval of Lemma `lem:walk` (ii)/(iii) that makes 9/16 not a
finite point (|A_1| = |A_2| = 2 - e = 7/8 = (q - r)/2 * kappa, kappa = 4/q = 1/4, q - r = 7 odd).
ASSERTS: (a) the three arcs tile [e - 1, e + 1) with lengths 2e - 2, 2 - e, 2 - e; (b) the walk's closing hit equals the exact
pointwise orbit (engine/tg_atlas.ell_point, the unfolded orbit of Def. `def:calc`, cap 500) at every launch k/1009 in (1/8, 1);
(c) the outcome classes are exactly the four intervals above, and on (7/8, 1) the walk gains +1 per period of 8 (Sigma = 1).
Not a measurement; a figure only, no claim registered.
Usage: python probes/s1091_figsA_above.py -> probes/figs/s1091_A_above.{pdf,png}   (NOT copied into tex/)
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
from matplotlib.patches import Wedge

from tg_atlas import ell_point

INK, INK2 = '#0b0b0b', '#52514e'
BLUE_FILL, BLUE2, ORANGE_FILL, GREY_FILL = '#cde2fb', '#a9cbf3', '#f6c3a9', '#e6e5e1'
G = Fr(9, 16)
E = 2 * G
BETA = 4 - 2 * E
ARCS = [(E - 1, 3 * E - 3, GREY_FILL, r'$\Delta_0$', 0), (3 * E - 3, 2 * E - 1, BLUE2, r'$\Delta_1$', 1),
        (2 * E - 1, E + 1, ORANGE_FILL, r'$\Delta_2$', -1)]
P = 1009


def d_of(X):
    for a, b, _c, _l, d in ARCS:
        if a <= X < b:
            return d
    raise ValueError(X)


def walk(s, cap=400):
    X, n, tr = s, 0, [(s, 0)]
    for j in range(cap):
        d = d_of(X)
        if d == -1 and n == 0:
            return 2 * j + 2, tr
        n += d
        X = X + BETA
        while X >= E + 1:
            X -= 2
        tr.append((X, n))
    return None, tr


def main():
    assert ARCS[0][0] == E - 1 and ARCS[-1][1] == E + 1 and all(ARCS[i][1] == ARCS[i + 1][0] for i in range(2))     # (a)
    assert [b - a for a, b, *_ in ARCS] == [2 * E - 2, 2 - E, 2 - E]
    cls = {}
    for k in range(1, P):
        s = Fr(k, P)
        if not (E - 1 < s < 1):
            continue
        ell, tr = walk(s)
        assert (ell or 0) == ell_point(E, s, 500), s                                                        # (b)
        cls.setdefault(ell, []).append(s)
    want = {4: (Fr(1, 8), Fr(3, 8)), 8: (Fr(3, 8), Fr(5, 8)), 12: (Fr(5, 8), Fr(7, 8)), None: (Fr(7, 8), Fr(1))}
    assert set(cls) == set(want) and all(want[k][0] < s < want[k][1] for k, ss in cls.items() for s in ss)      # (c)
    assert all(walk(s)[1][8][1] == 1 and walk(s)[1][16][1] == 2 for s in cls[None])
    print('classes', {k: (len(v), str(want[k])) for k, v in cls.items()})

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.3, 2.7), gridspec_kw=dict(width_ratios=[1, 1.45], wspace=0.25))
    # the circle: angle = pi (X - (e - 1)) counterclockwise from the top
    ang = lambda X: 90 - 180 * float(X - (E - 1))
    for a, b, col, lab, d in ARCS:
        ax.add_patch(Wedge((0, 0), 1.0, ang(b), ang(a), width=0.22, fc=col, ec='white', lw=1))
        m = (a + b) / 2
        r = 1.2
        ax.text(r * math.cos(math.radians(ang(m))), r * math.sin(math.radians(ang(m))),
                lab + ('' if d == 0 else (r', $+1$' if d > 0 else r', $-1$')), ha='center', va='center', fontsize=8.5)
    s0 = Fr(9, 10)                                                       # a launch of the non-closing interval
    ell, tr = walk(s0)
    for j, (X, n) in enumerate(tr[:8]):
        t = math.radians(ang(X))
        ax.plot([0.89 * math.cos(t)], [0.89 * math.sin(t)], 'o', ms=3, color=INK, zorder=5)
        ax.text(0.64 * math.cos(t), 0.64 * math.sin(t), '$%d$' % j, ha='center', va='center', fontsize=7.5)
    for X in (E - 1, Fr(1)):                                             # the launches (e - 1, 1)
        t = math.radians(ang(X))
        ax.plot([1.0 * math.cos(t), 1.08 * math.cos(t)], [1.0 * math.sin(t), 1.08 * math.sin(t)], color=INK, lw=1)
    ax.text(0, 0, r'$X_j$, $s = \frac{9}{10}$', ha='center', va='center', fontsize=7.5, color=INK2)
    ax.set_xlim(-1.45, 1.45)
    ax.set_ylim(-1.4, 1.4)
    ax.set_aspect('equal')
    ax.axis('off')
    # the walk n_j for one launch of each class
    reps = [(Fr(1, 4), 4, '#2c6fbb'), (Fr(1, 2), 8, '#d9622b'), (Fr(3, 4), 12, '#7a7974'), (s0, None, INK)]
    J = 24
    for s, ell, colr in reps:
        e2, tr = walk(s, cap=J)
        assert e2 == ell
        js = list(range(len(tr))) if ell is None else list(range(ell // 2))
        ns = [tr[j][1] for j in js]
        lab = (r'$s = %s$: closes at hit $%d$' % (tex_fr(s)[1:-1], ell)) if ell else (r'$s = %s$: never closes' % tex_fr(s)[1:-1])
        bx.plot(js, ns, marker='o', ms=2.2, lw=0.9, label=lab, color=colr)
        if ell:
            bx.plot([js[-1]], [-1], 'x', ms=4, color=colr)
    bx.axhline(0, color=INK2, lw=0.5)
    bx.axhline(-1, color=INK2, lw=0.5, ls=(0, (3, 2)))
    bx.set_xlabel('$j$ (hit $2j$)', labelpad=1)
    bx.set_ylabel('$n_j$')
    bx.set_xlim(-0.5, J + 0.5)
    bx.set_yticks([-1, 0, 1, 2, 3, 4, 5])
    bx.legend(fontsize=7, frameon=False, loc='lower right')
    for sp in ('top', 'right'):
        bx.spines[sp].set_visible(False)
    for ext in ('pdf', 'png'):
        fig.savefig('figs/fig_above.' + ext, dpi=200, bbox_inches='tight')
    print('wrote figs/fig_above.{pdf,png}')


def tex_fr(x):
    return '$%d$' % x if x.denominator == 1 else r'$\frac{%d}{%d}$' % (x.numerator, x.denominator)


if __name__ == '__main__':
    main()
