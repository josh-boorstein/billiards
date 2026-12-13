"""[Deposit] Figure 6 (fig_paramline.pdf): the parameter line in xi = 1/(2G) -- scales, bottom strips, the class (q <= 120), the limits of the
families, and the finite points of T_G with q <= 60 by lift status. Paper: "Non-degenerate finite points of a limit map lift to
irrational right triangles with finitely many perpendicular beams" (in preparation). Research name: probes/s1103_fig_paramline.py,
copied verbatim except imports (deposit names), the output path (figs/ under irrational_beams/; no copy into the paper's source
tree) and this paragraph. Run through run_all.py.

s1103 — beamcorr referee B22 (a): the parameter-line figure (`tex/beamcorr/fig_paramline.pdf`).

A figure, not a measurement: it draws objects the paper already states.  Panel (a) is scale -1, xi = 1/(2G) in (1, 2) (G in (1/4, 1/2)),
which is all bottom strip; panel (b) is xi in (2, 32) on a log axis, scales K = 0..3 with their bottom strips
((K+2)(K+3) - 1, (K+2)(K+3)) shaded.  Lanes, bottom to top:
  * class: the points of the class (eq:rule) with denominator q <= 120 — xi = [c_K; a_1, ..., a_n], c_K = (K+2)(K+3) - 1, n odd,
    a_1 odd, a_2..a_n even, last digit >= 2 (III Thm 1, as quoted in beamcorr §striplift);
  * families: the (F) corners xi = J(J+1) (Cor. Flimits), the (ST) row xi = [1; 2j - 1] (j >= 2), the four-beam family at G = 1/4;
  * census: the 37 in-range finite points with q <= 60 (data/s979_limit_census_Q60.json) by verdict as printed in beamcorr §near
    (lifts by Theorem L: 30; degenerate, finite in every panel tested: 7/32, 3/40; degenerate, a gap opens: 5/28, 7/40, 9/40, 9/52,
    11/52), and the five not in range (15/52, 19/56, 19/52, 13/32, 19/44); ↓s1104 (referee R3 (a)): the lift allows steps m + 1, and
    15/52, 19/56, 19/52, 19/44 are non-degenerate (probes/s1104_overstep_lift.py), 13/32 degenerate — drawn as two kinds.
Check (asserted): the census reproduces the paper's counts 30 / 2 / 5, every class point lies in its bottom strip, and every in-range
census point that is a class point is marked "lifts".
Usage: .venv/bin/python3.13 probes/s1103_fig_paramline.py  -> tex/beamcorr/fig_paramline.pdf
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
import math
from fractions import Fraction as Fr

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams['pdf.fonttype'] = 42                  # TrueType: Hexagon safe-PDF (s900, s909)
plt.rcParams['mathtext.fontset'] = 'cm'

OUT = 'figs/fig_paramline.pdf'
BLUE, ORANGE, INK, GREY, BAND, STRIP = '#257de0', '#f47230', '#1a1a1a', '#8a8a8a', '#f4f4f4', '#e2e2e2'
DEGEN_FINITE = {Fr(7, 32), Fr(3, 40)}
DEGEN_GAP = {Fr(5, 28), Fr(7, 40), Fr(9, 40), Fr(9, 52), Fr(11, 52)}
NOT_IN_RANGE = [Fr(15, 52), Fr(19, 56), Fr(19, 52), Fr(13, 32), Fr(19, 44)]


def cf(x):
    out = []
    while True:
        a = x.numerator // x.denominator
        out.append(a)
        x -= a
        if x == 0:
            return out
        x = 1 / x


def in_class(G):
    """xi = 1/(2G) = [c_K; a_1..a_n] with c_K = (K+2)(K+3) - 1, n odd, a_1 odd, a_2..a_n even (expansion with last digit >= 2)."""
    d = cf(1 / (2 * G))
    c, tail = d[0], d[1:]
    if c not in {(K + 2) * (K + 3) - 1 for K in range(-1, 12)} or not tail:
        return False
    return len(tail) % 2 == 1 and tail[0] % 2 == 1 and all(a % 2 == 0 for a in tail[1:]) and tail[-1] >= 2


def class_points(qmax=120):
    return sorted({Fr(r, q) for q in range(2, qmax + 1) for r in range(1, q // 2) if Fr(r, q).denominator == q
                   and in_class(Fr(r, q))})


def main():
    census = [Fr(r['G']) for r in json.load(open('data/limit_census_Q60.json'))]
    lifts = [g for g in census if g not in DEGEN_FINITE | DEGEN_GAP]
    assert (len(lifts), len(DEGEN_FINITE & set(census)), len(DEGEN_GAP & set(census))) == (30, 2, 5), 'census counts'
    cls = class_points()
    assert all(g.denominator % 4 == 0 for g in cls), 'class point with 4 not dividing q'
    for g in cls:
        x = 1 / (2 * g)
        K = next(k for k in range(-1, 12) if (k + 1) * (k + 2) < x < (k + 2) * (k + 3))
        assert (K + 2) * (K + 3) - 1 < x, ('class point off its bottom strip', g)
    assert all(g in lifts for g in cls if g.denominator <= 60 and g in census), 'a class point not marked lifts'

    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.0, 2.3), gridspec_kw=dict(width_ratios=[1, 1.6], wspace=0.08), sharey=True)
    lanes = dict(cls=0.0, fam=1.0, cen=2.0)
    for ax, lo, hi in ((axa, 1.0, 2.0), (axb, 2.0, 32.0)):
        ax.set_xlim(lo, hi)
        ax.set_ylim(-0.6, 2.6)
        for K in range(-1, 4):
            a, b = (K + 1) * (K + 2), (K + 2) * (K + 3)
            ax.axvspan(max(a, lo), min(b, hi), color=BAND if K % 2 else 'white', zorder=0, lw=0)
            ax.axvspan(max(b - 1, lo), min(b, hi), color=STRIP, zorder=0, lw=0)
            if lo < (a + b) / 2 < hi or (K == -1 and lo == 1.0):
                ax.text((max(a, lo) * min(b, hi)) ** 0.5 if hi > 2 else 1.5, 2.48, f'$K = {K}$', ha='center', va='center', fontsize=7)
        for y in lanes.values():
            ax.axhline(y, color='#bdbdbd', lw=0.6, zorder=1)
        ax.tick_params(axis='y', length=0)
        for s in ('top', 'right', 'left'):
            ax.spines[s].set_visible(False)

    def xi(g):
        return float(1 / (2 * g))

    # s1112 (referee B B28 (c)): the census lane is spread over three rows where neighbours crowd (panel x-distance, log in (b))
    cen_all = sorted(set(census) | set(NOT_IN_RANGE), key=xi)
    dy, prev, k = {}, None, 0
    for g in cen_all:
        u = xi(g) if xi(g) < 2 else 1 + 0.35 * math.log(xi(g) / 2)
        k = (k + 1) % 3 if prev is not None and u - prev < 0.035 else 0
        dy[g] = (0.0, 0.22, -0.22)[k]
        prev = u

    def put(gs, lane, **kw):
        for ax, lo, hi in ((axa, 1.0, 2.0), (axb, 2.0, 32.0)):
            sel = [g for g in gs if lo <= xi(g) < hi or (hi == 32.0 and xi(g) == hi)]
            ys = [lanes[lane] + (dy[g] if lane == 'cen' else 0.0) for g in sel]
            ax.scatter([xi(g) for g in sel], ys, zorder=3, clip_on=False, **kw)

    put(cls, 'cls', s=14, marker='|', color=INK, linewidths=0.9)
    st = [Fr(1, 2) - Fr(1, 4 * j) for j in range(2, 40)]
    corners = [Fr(1, 2 * J * (J + 1)) for J in range(1, 6)]
    put(st, 'fam', s=16, marker='o', facecolors='white', edgecolors=INK, linewidths=0.8, label='(ST) row')
    put(corners, 'fam', s=30, marker='D', color=INK, label='(F) corners')
    put([Fr(1, 4)], 'fam', s=60, marker='*', color=ORANGE, label='four-beam family')
    put(lifts, 'cen', s=18, marker='o', color=BLUE, label='non-degenerate (lifts)')
    put(sorted(DEGEN_FINITE), 'cen', s=22, marker='s', facecolors='white', edgecolors=ORANGE, linewidths=1.1,
        label='degenerate, finite where tested')
    put(sorted(DEGEN_GAP), 'cen', s=26, marker='x', color=INK, linewidths=1.1, label='degenerate, a gap opens')
    put([g for g in NOT_IN_RANGE if g != Fr(13, 32)], 'cen', s=26, marker='^', color=BLUE, label='step $m+1$, non-degenerate (lifts)')
    put([Fr(13, 32)], 'cen', s=24, marker='^', facecolors='white', edgecolors=GREY, linewidths=1.0, label='step $m+1$, degenerate')

    axa.set_yticks(list(lanes.values()))
    axa.set_yticklabels([r'class, $q \leq 120$', 'families', r'census, $q \leq 60$'], fontsize=7.5)
    axa.set_xticks([1, 4 / 3, 2])
    axa.set_xticklabels(['$1$', r'$\frac{4}{3}$', '$2$'], fontsize=7.5)
    axa.set_xlabel(r'(a) $\xi = 1/(2G)$, scale $-1$', fontsize=8)
    axb.set_xscale('log')
    axb.set_xticks([2, 3, 6, 12, 20, 30])
    axb.set_xticklabels(['2', '3', '6', '12', '20', '30'], fontsize=7.5)
    axb.minorticks_off()
    axb.set_xlabel(r'(b) $\xi$ (log scale); bottom strips shaded', fontsize=8)
    h, l = axb.get_legend_handles_labels()
    ha, la = axa.get_legend_handles_labels()
    seen = dict(zip(la + l, ha + h))
    order = ['(ST) row', '(F) corners', 'four-beam family', 'non-degenerate (lifts)', 'degenerate, finite where tested',
             'degenerate, a gap opens', 'step $m+1$, non-degenerate (lifts)', 'step $m+1$, degenerate']
    fig.legend([seen[k] for k in order if k in seen], [k for k in order if k in seen], loc='upper center', ncol=4, fontsize=7,
               frameon=False, bbox_to_anchor=(0.55, 1.13), handletextpad=0.3, columnspacing=1.0)
    fig.savefig(OUT, bbox_inches='tight')
    print(dict(class_points=len(cls), census=len(census), lifts=len(lifts), out=OUT))


if __name__ == '__main__':
    main()
