"""[Deposit] TGT, Figure 4 (fig:rstep). Run by run_tgt.py. Paper: TGT = "Perpendicular beams in right triangles: above G = 1/4, every
staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on" (in
preparation).
Research name: probes/s1169_fig_rstep.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any), the output paths (figs/ under beam_panels/; no copy into the paper's source tree) and this paragraph.

s1169 -- tgt referee B B36(c) (user: add all four figures): one R induction step of Theorem thm:gap.

Image exchange gamma~ = the panel of pair 0 at m = 8, e = 1.1 (Corollary cor:panel (i); kappa_0(1.1) < lambda, so R applies);
source gamma = Phi_R^{-1}(gamma~): f_h = g~_{h+1}, g_h = f_{h-1} + f_h - f~_h with f_{-1} := g~_0 (thm:gap, R). Drawn: each level
Lambda~_h of gamma~ with its pieces D~, U~, Z~ (pale), and inside it the sub-staircase Y_h = [f_{h-1} - g_h, f_{h-1} + f_h) with the
source pieces D_h (top g_h of D~_h), U_h (bottom g_{h+1} of U~_h), Z_h (rest of U~_h); arrows: the block U Z D of one point of Z_0.
CONTROLS (asserted; written before the first run):
  (1) validity of gamma (g_h >= 0, f_h >= g_{h+1}) and g~_0 >= g_0;
  (2) CONJUGACY on 4000 random points of Y: the first return of the gamma~ exchange to Y, read as a token block, is sigma_R(X) for the
      source token X of psi(y), and lands at psi^{-1} of the source landing (|error| < 1e-12); a level-0 D is a close on both sides;
  (3) FIRING: with psi_h(y) = y - f_{h-1} (the + g_h dropped), (2) must fail on some point.
Not pre-registered: a figure.  PRIOR ART: tgt figures fig:stair (the exchange itself), fig:atlas, fig:regions, fig:chain; none draws
  an induction.  DATA: none (closed forms).
Run: .venv/bin/python3.13 probes/s1169_fig_rstep.py -> tex/tgt/fig_rstep.pdf, data/scratch/s1169/fig_rstep.png
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import math
import os
import random

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

M, E = 8, 1.1
AL = math.pi / (2 * M + E)
LAM = 2 * math.cos(AL)
U = lambda x: math.sin(x * AL) / math.sin(AL)
HC = (M - 1) // 2
gt = [U(2 * h + 1) - U(E + 2 * h - 1) for h in range(HC + 2)]
ft = [U(E + 2 * h + 1) - U(2 * h + 1) for h in range(HC + 1)]
gt[HC + 1] = 0.0                                     # even cap: g~_{H_c + 1} = 0 (prop:cap (3)); exact zero
fs = {h: gt[h + 1] for h in range(HC + 1)}           # source f_h
fs[-1] = gt[0]                                       # f_{-1} := g~_0
gs = {h: fs[h - 1] + fs[h] - ft[h] for h in range(HC + 1)}
gs[HC + 1] = 0.0
Ls = {h: gs[h] + fs[h] for h in range(HC + 1)}
Lt = {h: gt[h] + ft[h] for h in range(HC + 1)}

# (1) validity
kappa0 = math.sin(E * AL / 2) / math.sin((1 - E / 2) * AL)
assert kappa0 < LAM, kappa0
assert all(gs[h] >= -1e-12 for h in range(HC + 1)) and all(fs[h] >= gs[h + 1] - 1e-12 for h in range(HC + 1))
assert gt[0] >= gs[0]
print(f'CONTROL (1): gamma valid, g~_0 = {gt[0]:.4f} >= g_0 = {gs[0]:.4f}; kappa_0 = {kappa0:.4f} < lambda = {LAM:.4f}')


def step(g, f, h, y):
    """Proposition prop:stair at a level h >= 1 (or h = 0, non-D): (token, new level, new y); None for a level-0 D (close)."""
    if y < g[h]:
        return ('D', None, None) if h == 0 else ('D', h - 1, y + f[h - 1] - g[h])
    if y < g[h] + g[h + 1]:
        return 'U', h + 1, y - g[h] + f[h + 1]
    return 'Z', h, y - g[h] - g[h + 1]


gtd, ftd = dict(enumerate(gt)), dict(enumerate(ft))
ftd[-1] = 0.0
Y = {h: (fs[h - 1] - gs[h], fs[h - 1] + fs[h]) for h in range(HC + 1)}
for h in range(HC + 1):
    assert -1e-12 <= Y[h][0] and Y[h][1] <= Lt[h] + 1e-12 and abs((Y[h][1] - Y[h][0]) - Ls[h]) < 1e-12


def in_Y(h, y):
    a, b = Y[h]
    return a <= y < b


def check(shift_g=True, n=4000, seed=1):
    rnd = random.Random(seed)
    psi = lambda h, y: y - fs[h - 1] + (gs[h] if shift_g else 0.0)
    psii = lambda h, x: x + fs[h - 1] - (gs[h] if shift_g else 0.0)
    bad = 0
    for _ in range(n):
        h = rnd.randrange(HC + 1)
        y = rnd.uniform(*Y[h])
        x = psi(h, y)
        if not (0 <= x < Ls[h]):
            bad += 1
            continue
        X, h2, x2 = step(gs, fs, h, x)
        want = {'D': 'D', 'U': 'U', 'Z': 'UZD'}[X]
        word, hh, yy = '', h, y
        for _k in range(6):
            t, hh, yy = step(gtd, ftd, hh, yy)
            word += t
            if hh is None or in_Y(hh, yy):
                break
        ok = word == want and ((h2 is None and hh is None) or
                               (h2 is not None and hh == h2 and abs(psi(hh, yy) - x2) < 1e-12))
        bad += not ok
    return bad


assert check() == 0
print('CONTROL (2): first return to Y = psi-conjugate of the source exchange, block sigma_R(X), on 4000 points')
nb = check(shift_g=False)
assert nb > 0
print(f'CONTROL (3) fires: psi without + g_h fails on {nb}/4000 points')

# ---- figure: levels 0..2 (the cap level 3 is short and adds nothing)
HD = 2
COLT = {'D': '#f2c6c7', 'U': '#c9e5cf', 'Z': '#c7d3ea'}
COLS = {'D': '#c44e52', 'U': '#55a868', 'Z': '#4c72b0'}
fig, ax = plt.subplots(figsize=(5.6, 2.5))
for h in range(HD + 1):
    base = 1.0 * h
    tp = {'D': (0, gt[h]), 'U': (gt[h], gt[h] + gt[h + 1]), 'Z': (gt[h] + gt[h + 1], Lt[h])}
    for k, (a, b) in tp.items():
        ax.add_patch(Rectangle((a, base + 0.08), b - a, 0.22, fc=COLT[k], ec='0.5', lw=0.4))
        if b - a > 0.15:
            ax.text((a + b) / 2, base + 0.19, rf'$\tilde{{\mathtt{{{k}}}}}_{h}$', fontsize=6.5, ha='center', va='center')
    a0 = Y[h][0]
    sp = {'D': (a0, a0 + gs[h]), 'U': (a0 + gs[h], a0 + gs[h] + gs[h + 1]), 'Z': (a0 + gs[h] + gs[h + 1], Y[h][1])}
    for k, (a, b) in sp.items():
        ax.add_patch(Rectangle((a, base - 0.18), b - a, 0.22, fc=COLS[k], ec='0.2', lw=0.4, alpha=0.85))
        if b - a > 0.12:
            ax.text((a + b) / 2, base - 0.07, rf'$\mathtt{{{k}}}_{h}$', fontsize=6.5, ha='center', va='center', color='white')
    ax.text(-0.08, base + 0.19, rf'$\tilde\Lambda_{h}$', fontsize=7, ha='right', va='center')
    ax.text(-0.08, base - 0.07, rf'$Y_{h}$', fontsize=7, ha='right', va='center')
# the block U Z D of one point of Z_0
a, b = Y[0][0] + gs[0] + gs[1], Y[0][1]
y0 = (a + b) / 2
pts = [(0, y0)]
hh, yy = 0, y0
for _ in range(3):
    _t, hh, yy = step(gtd, ftd, hh, yy)
    pts.append((hh, yy))
assert [p[0] for p in pts] == [0, 1, 1, 0] and in_Y(0, pts[-1][1])
TOPB, BOTB = 0.30, 0.08                               # top and bottom edge of a Lambda~ bar, above its level base
segs = [((pts[0][1], 0 + TOPB), (pts[1][1], 1 + BOTB), 0.0, r'$\tilde{\mathtt{U}}$', (0.04, -0.05)),
        ((pts[1][1], 1 + TOPB), (pts[2][1], 1 + TOPB), 0.25, r'$\tilde{\mathtt{Z}}$', (0.0, 0.28)),
        ((pts[2][1], 1 + BOTB), (pts[3][1], 0 + TOPB), 0.0, r'$\tilde{\mathtt{D}}$', (-0.07, 0.0))]
assert pts[2][1] < Y[1][0] and pts[1][1] > Y[1][1]     # arrows 1 and 3 clear the Y_1 bar
for p, q, rad, lab, (dx, dy) in segs:
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle='->', mutation_scale=7, lw=0.7, color='0.1',
                                 connectionstyle=f'arc3,rad={rad}'))
    ax.text((p[0] + q[0]) / 2 + dx, (p[1] + q[1]) / 2 + dy, lab, fontsize=7, ha='center', va='center')
for hh, yy in pts:
    ax.plot([yy], [hh + 0.19], 'k.', ms=3)
ax.set_xlim(-0.35, max(Lt[h] for h in range(HD + 1)) + 0.05)
ax.set_ylim(-0.3, HD + 0.45)
ax.axis('off')
fig.tight_layout()
fig.savefig('figs/fig_rstep.pdf', bbox_inches='tight')
fig.savefig('figs/fig_rstep.png', dpi=220, bbox_inches='tight')
print('levels:', {h: (round(Lt[h], 3), tuple(round(v, 3) for v in Y[h])) for h in range(HD + 1)})
print('-> figs/fig_rstep.pdf, figs/fig_rstep.png')
