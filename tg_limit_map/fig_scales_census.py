"""[Deposit] Figure 1 of III (fig0.pdf): Theorem 1 on the parameter line, one row per scale K = -1..3, with the census points outside the
theorems overlaid; asserts the counts of Table 1 and Section 5. Paper III: "The limit map of perpendicular beams in right
triangles III: one continued-fraction rule for the staying finite points on the bottom strip of every scale". Research name:
probes/s1091_figsB_scales.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under tg_limit_map/; no copy
into the paper's source tree) and this paragraph. Run through run_all.py. The one-room-up points are read from
data/strip_census.json (strip_census.py; research data/s1006_strip_census.json, the same file).

s1091 (queue s1090-d, referee A on (B) R20 + R21) — Figure 1 of T_G II (fig:scales), redrawn. A FIGURE, no claim.

What changed against probes/s1007_fig_scales.py (same objects, same statements):
  * R21: G INCREASES to the right in every row (the strip names follow G). Each row is still piecewise linear IN xi = 1/(2G):
    bottom strip [c_K + 1, c_K] -> [0, XB] (so it is the LEFT end of the row, the smallest-G end), the rest
    [c_K, (K+1)(K+2)] -> [XB, 1]; tick labels are the G values of the strip boundaries.
  * R20: the census finite points OUTSIDE the theorems are overlaid in a lane above each row (purple rug):
      - q <= 128 (data/s1021_finite_atlas_Q128.json, the census of T_G I sec:census, exact, cap max(200, 12q); regions sorted
        exactly as probes/s1075_census_coverage.py = Table tab:coverage): the 29 not-in-range points of (1/4, 1/2) (K = -1), the
        38 points of the door (1/6, 1/4) (K = 0), the upper-strip points of K = 1, 2, 3 (10, 1, 1; the one at K = 5 is off the
        figure);
      - one room up on the bottom strips K = 0, 1, 2 (data/s1006_strip_census.json, general_triangles.md §s1006 (2): q <= 300, 400,
        500, s979 split_fans cap 3q + 40): 11, 5, 2 points, off the rule, max level K + 3 or K + 4.
    Distinct marker (rug lane, purple), so they cannot be confused with the class ticks (black, inside the bottom strip) or with
    the circles / triangles of [FPA, Thm A] (orange, kept).
Source definitions: tg1b.tex sec:intro "Every scale" (scales, c_K, strips), Theorem 1 (eq:rule), thm:empty, prop:corners,
tab:coverage, sec:rest "Beyond the bottom strips".

ASSERTS (each fires if the figure were wrong):
  - class ticks satisfy eq:rule (digit parities, last digit >= 2) — rebuilt from the digits, and each tick re-tested by the
    independent rule() of s1075_census_coverage;
  - every census point lies where it is drawn: its region is recomputed from G; NONE falls on a grey (thm:empty) or hatched
    (G > 1/2) region; the q <= 128 class points are exactly on ticks of eq:rule (rule() true) and are not overlaid;
  - the overlay counts equal Table tab:coverage (29, 38, 10 + 1 + 1 [+1 at K = 5]) and sec:rest (11, 5, 2);
  - every one-room-up point is on the bottom strip, off the rule, with max level in {K + 3, K + 4} (sec:rest text);
  - orientation: x(G) is increasing in G on every row (checked on a grid of exact G).
Output probes/figs/s1091_B_scales.{pdf,png}. Not copied into tex/.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import json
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

from fig_scales import class_thetas, frac_tex, DEN
from census_coverage import region, rule

XB = 0.48          # width of the bottom strip in each row (left end)
INK, INK2 = '#0b0b0b', '#52514e'
BLUE_FILL, ORANGE = '#cde2fb', '#eb6834'
GREY = '#bdbcb8'
PURPLE = '#6a2c91'
KS = [-1, 0, 1, 2, 3]


def row_map(K):
    L = Fr(1, 2) if K == -1 else Fr((K + 1) * (K + 2))   # smallest xi of the row (largest G)
    c = (K + 2) * (K + 3) - 1
    def x(xi):
        xi = Fr(xi)
        if xi >= c:                                    # bottom strip, xi in [c, c+1] -> [XB, 0]
            return float(XB * (c + 1 - xi))
        return float(XB + (1 - XB) * (c - xi) / (c - L))
    return L, c, x


def scale_of(xi):
    if xi < 2:
        return -1
    K = 0
    while not (K + 1) * (K + 2) <= xi <= (K + 2) * (K + 3):
        K += 1
    return K


def census_overlay():
    """{K: [(xi, kind)]} of the census finite points outside the theorems, with the counts asserted."""
    out = {K: [] for K in KS}
    d = json.load(open('data/finite_atlas_Q128.json'))
    cnt = {}
    for r in d['rows']:
        reg = region(r)
        cnt[reg] = cnt.get(reg, 0) + 1
        G = Fr(r['G']); xi = 1 / (2 * G)
        if reg.startswith('class'):
            K = int(reg.split('=')[1])
            assert rule(xi, (K + 2) * (K + 3) - 1)
            continue
        if reg == 'corner':
            continue
        assert not reg.startswith('middle') and reg != '(1/8,1/6)', reg      # thm:empty
        assert G < Fr(1, 2), r['G']                                          # hatched region empty
        K = scale_of(xi)
        if K >= 0 and K % 3 != 1:          # s1092 (B) B13: [TGV, Cor. 1] empties (K+1)(K+3) < xi < (K+2)^2, drawn grey
            assert not ((K + 1) * (K + 3) < xi < (K + 2) ** 2), (r['G'], K)
        if K in out:
            out[K].append((xi, reg))
    assert cnt['bottom K=-1, not in range'] == 29 and cnt['door'] == 38, cnt
    assert (cnt['upper K=1'], cnt['upper K=2'], cnt['upper K=3'], cnt['upper K=5']) == (10, 1, 1, 1), cnt
    assert not any(k.startswith('bottom K=') and 'off the rule' in k for k in cnt), cnt   # tab:coverage caption
    s = json.load(open('data/strip_census.json'))
    nup = {}
    for key, blk in s.items():
        K = int(key.split('=')[1])
        c = (K + 2) * (K + 3) - 1
        for r in blk['finite']:
            G = Fr(r['G']); xi = 1 / (2 * G)
            assert c < xi < c + 1 and r['strip'] == 'bottom', r              # no finite point on the middle strip
            assert rule(xi, c) == r['in_class'], r
            if r['in_class']:
                assert r['maxlevel'] <= K + 2, r
                continue
            assert r['maxlevel'] in (K + 3, K + 4) and not r['delta_pos'], r
            out[K].append((xi, 'one room up'))
            nup[K] = nup.get(K, 0) + 1
    assert nup == {0: 11, 1: 5, 2: 2}, nup
    return out, {k: s['K=%d' % k]['Qmax'] for k in (0, 1, 2)}


def main():
    th = class_thetas()
    for t in th:                                                     # independent re-test of every tick
        assert rule(1 + t, 1), t
    over, qmax = census_overlay()
    fig, ax = plt.subplots(figsize=(5.2, 3.9))
    H, GAP = 0.40, 0.80
    for r, K in enumerate(KS):
        y0 = (len(KS) - 1 - r) * (H + GAP)
        L, c, x = row_map(K)
        R = c + 1
        Gs = [Fr(1, 2 * R) + (Fr(1, 2 * L) - Fr(1, 2 * R)) * Fr(i, 400) for i in range(401)]
        xs = [x(1 / (2 * g)) for g in Gs]
        assert all(a < b for a, b in zip(xs, xs[1:])), K               # G increases to the right
        def band(a, b, **kw):
            xa, xb = sorted((x(a), x(b)))
            ax.add_patch(Rectangle((xa, y0), xb - xa, H, lw=0, **kw))
        band(c, R, fc=BLUE_FILL)
        if K == -1:
            band(L, c, fc='white', hatch='////', ec=GREY)
        elif K == 0:
            band(2, 3, fc='white')
            band(3, c, fc=GREY)
        else:
            band(L, (K + 2) ** 2, fc='white')
            band((K + 2) ** 2, c, fc=GREY)
            if K % 3 != 1:                 # s1092 (B) B13: top of the upper strip, no finite point [TGV, Cor. 1]
                band((K + 1) * (K + 3), (K + 2) ** 2, fc=GREY)
        ax.add_patch(Rectangle((0, y0), 1, H, fill=False, ec=INK2, lw=0.6))
        hgt = {1: 1.0, 3: 0.62, 5: 0.36}
        for t, n in th.items():
            xx = x(c + t)
            ax.plot([xx, xx], [y0, y0 + H * hgt[n]], color=INK, lw=0.45, solid_capstyle='butt')
        # census overlay: rug lane just above the row
        for xi, kind in over[K]:
            xx = x(xi)
            ax.plot([xx, xx], [y0 + H + 0.03, y0 + H + 0.15], color=PURPLE, lw=0.55, solid_capstyle='butt',
                    clip_on=False)
        if K == -1:
            for j in range(2, 9):
                ax.plot(x(1 + Fr(1, 2 * j - 1)), y0 + H + 0.27, 'o', ms=3.2, mfc='white', mec=ORANGE, mew=0.9,
                        clip_on=False)
        ax.plot(0.0, y0 + H + 0.27, 'v', ms=4.2, color=ORANGE, clip_on=False)     # corner xi = c_K + 1 = J(J+1)
        ax.text(-0.015, y0 + H / 2, r'$K = %d$' % K, ha='right', va='center')
        if K == -1:
            labs = [R, c, L]
        elif K == 0:
            labs = [R, c, 4, 3, L]
        else:
            labs = [R, c, (K + 2) ** 2, L]
        for v in labs:
            g = Fr(1, 2 * Fr(v))
            ax.text(x(v), y0 - 0.05, '$%s$' % frac_tex(g), ha='center', va='top', fontsize=8.5, color=INK2)
        lo = r'\frac{1}{2}' if K == -1 else '%d' % L
        ax.text(1.03, y0 + H / 2, r'$%s < \xi < %d$' % (lo, R), ha='left', va='center', fontsize=8.5, color=INK2)
    yl = -0.66
    items = [(dict(fc=BLUE_FILL), 'bottom strip; ticks: the class', 0.0, yl),
             (dict(fc=GREY), 'no finite point', 0.62, yl),   # s1092 (B) B13: (1/8, 1/6) by [TGV, Cor. 1]
             (dict(fc='white'), 'not classified', 0.0, yl - 0.26),
             (dict(fc='white', hatch='////', ec=GREY), r'no finite point ($G > \frac{1}{2}$)', 0.62, yl - 0.26)]
    for kw, txt, xl, yy in items:
        kw = dict(kw); kw.setdefault('lw', 0)
        ax.add_patch(Rectangle((xl, yy), 0.035, 0.16, **kw))
        ax.add_patch(Rectangle((xl, yy), 0.035, 0.16, fill=False, ec=INK2, lw=0.4))
        ax.text(xl + 0.045, yy + 0.08, txt, va='center', ha='left', fontsize=8.5)
    yy = yl - 0.52
    ax.plot([0.0175, 0.0175], [yy + 0.02, yy + 0.14], color=PURPLE, lw=0.9)
    ax.text(0.045, yy + 0.08, 'census finite points outside the theorems', va='center', ha='left', fontsize=8.5)
    ax.text(0.5, (len(KS) - 1) * (H + GAP) + H + 0.42, r'$G$ increasing $\rightarrow$', ha='center',
            va='bottom', fontsize=8.5, color=INK2)
    ax.set_xlim(-0.1, 1.22)
    ax.set_ylim(yy - 0.06, (len(KS) - 1) * (H + GAP) + H + 0.55)
    ax.axis('off')
    for ext in ('pdf', 'png'):
        fig.savefig('figs/fig0.' + ext, dpi=200, bbox_inches='tight')
    print('ticks:', len(th), ' by n:', {n: sum(1 for v in th.values() if v == n) for n in (1, 3, 5)}, ' DEN', DEN)
    print('overlay per row:', {K: len(v) for K, v in over.items()}, ' one-room-up qmax', qmax)
    for K in KS:
        kinds = {}
        for _, k in over[K]:
            kinds[k] = kinds.get(k, 0) + 1
        print('  K =', K, kinds)
    print('wrote figs/fig0.{pdf,png}\nALL_OK')


if __name__ == '__main__':
    main()
