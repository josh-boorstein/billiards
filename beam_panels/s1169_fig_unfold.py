"""[Deposit] Figure fig:unfold of CNT and of TGT (fig_unfold.pdf, the same file in both papers): the unfolding and the windows of
Section 2. Run by run_count.py and run_tgt.py. Papers: CNT = "Perpendicular beams in right triangles: for all but countably many
acute angles between pi/(2m + 2) and pi/(2m + 1), exactly m beams stay in the first pair of levels" (in preparation); TGT =
"Perpendicular beams in right triangles: above G = 1/4, every staying cell of the limit map has a closed-form region in each
panel, non-empty exactly from a threshold panel on" (in preparation).
Research name: probes/s1169_fig_unfold.py, copied verbatim except the import of _setup, the output paths (figs/ under
beam_panels/; no copy into the paper's source tree) and this paragraph.

s1169 -- tgt referee B B36(a) (user: add all four figures): the unfolding and the windows of Section 2.

Left: the unfolding of [FPA, Section 3] at m = 3, e = 1.4 (alpha = pi/7.4): the rays j*alpha about the acute vertex O, the circle of radius
cot(alpha), and the copies S_k of the leg L_1, tangent to that circle at angle 2k*alpha, offsets t in [-1, 1]; one trajectory launched
perpendicularly from S_0 at height s, reflected in the S_k it meets. Right: the moment axis with the window (U_{l-1}, U_{l+1}) of each
hit's label l and the reflection p -> c_l - p (Lemma lem:window).
CONTROLS (asserted; written before the first run):
  (1) the endpoints t = +-1 of S_k lie on the rays (2k +- 1)*alpha at radius 1/sin(alpha) (adjacent S_k meet);
  (2) LEMMA lem:window on 20000 random lines and segments: with l read off p + p' = c_l = 2 cot(alpha) sin(l alpha), |t| < 1 iff
      p in (U_{l-1}, U_{l+1}), and then p' = c_l - p (to 1e-9); every drawn hit passes the same test;
  (3) FIRING: with the window shifted to (U_l, U_{l+2}), (2) must fail.
  (4) (added after the first run, which tracked hits in the plane and drew a wrong second hit, label 1.2) the drawn trajectory,
      tracked on the branched cover, has labels alternating between e + 2Z and 2Z, as pair 0's system requires.
Not pre-registered: a figure.  PRIOR ART: tgt has no unfolding figure (B36(a)); [FPA] Section 3 draws the unfolding (not reproduced).
DATA: none.
Run: .venv/bin/python3.13 probes/s1169_fig_unfold.py -> tex/tgt/fig_unfold.pdf, data/scratch/s1169/fig_unfold.png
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
from matplotlib.patches import Circle, FancyArrowPatch  # noqa: E402

M, E = 3, 1.4
AL = math.pi / (2 * M + E)
CT = 1 / math.tan(AL)
U = lambda x: math.sin(x * AL) / math.sin(AL)
KS = range(-2, 4)                                   # S_k drawn; angles -5 alpha .. 7 alpha < pi + alpha


def seg(k):
    th = 2 * k * AL
    c, n, tg = (CT * math.cos(th), CT * math.sin(th)), (math.cos(th), math.sin(th)), (-math.sin(th), math.cos(th))
    return c, n, tg


# (1)
for k in KS:
    c, n, tg = seg(k)
    for sgn in (1, -1):
        P = (c[0] + sgn * tg[0], c[1] + sgn * tg[1])
        r, ang = math.hypot(*P), math.atan2(P[1], P[0])
        assert abs(r - 1 / math.sin(AL)) < 1e-12
        assert abs(math.remainder(ang - (2 * k + sgn) * AL, 2 * math.pi)) < 1e-12
print('CONTROL (1): S_k endpoints on the rays (2k +- 1) alpha at radius 1/sin alpha')


def moment(X, d):
    """signed distance from O of the line through X with direction d (sign: O on the left is positive)."""
    return X[0] * d[1] - X[1] * d[0]


def hit(X, d, k):
    """intersection of the ray X + lam d with the line of S_k: (lam, t) or None."""
    c, n, tg = seg(k)
    den = d[0] * n[0] + d[1] * n[1]
    if abs(den) < 1e-14:
        return None
    lam = (CT - (X[0] * n[0] + X[1] * n[1])) / den
    P = (X[0] + lam * d[0], X[1] + lam * d[1])
    t = (P[0] - c[0]) * tg[0] + (P[1] - c[1]) * tg[1]
    return lam, t, P


def reflect(d, k):
    _, n, _ = seg(k)
    dn = d[0] * n[0] + d[1] * n[1]
    return (d[0] - 2 * dn * n[0], d[1] - 2 * dn * n[1])


def label(p, p2):
    v = (p + p2) / (2 * CT)
    return math.asin(max(-1.0, min(1.0, v))) / AL


def window_ok(p, p2, t, shift=0.0):
    l = label(p, p2)
    inwin = U(l - 1 + shift) < p < U(l + 1 + shift)
    return inwin == (abs(t) < 1) and (not inwin or abs(p2 - (2 * CT * math.sin(l * AL) - p)) < 1e-9)


def check(shift=0.0, n=20000, seed=3):
    rnd = random.Random(seed)
    bad = 0
    for _ in range(n):
        k = rnd.choice(list(KS))
        c, nk, tg = seg(k)
        t = rnd.uniform(-1.6, 1.6)                   # hit point on the line of S_k, inside or outside the segment
        P = (c[0] + t * tg[0], c[1] + t * tg[1])
        a = rnd.uniform(0.05, math.pi - 0.05)        # incoming direction, pointing into the segment (d . n > 0)
        d = (math.cos(a) * nk[0] - math.sin(a) * nk[1] * 0, 0)
        d = (nk[0] * math.sin(a) + tg[0] * math.cos(a), nk[1] * math.sin(a) + tg[1] * math.cos(a))
        p = moment(P, d)
        p2 = moment(P, reflect(d, k))
        if p <= 0:                                   # Lemma lem:window concerns positive moments (the step direction)
            continue
        bad += not window_ok(p, p2, t, shift)
    return bad


assert check() == 0
print('CONTROL (2): Lemma lem:window holds on 20000 random hits')
nb = check(shift=1.0)
assert nb > 0
print(f'CONTROL (3) fires: shifted windows fail on {nb} hits')

# ---- one trajectory from S_0 at height s, on the branched cover: track the unwrapped polar angle, accept S_k on its own sheet
S0 = 0.62
assert U(E - 1) < S0 < 1                             # a staircase launch (Corollary cor:panel (i))
KT = range(-1, 2 * M + 3)                            # sheets: theta_k = 2k alpha unwrapped
X, d = (CT, S0), (-1.0, 0.0)
phiX = math.atan2(S0, CT)
path, moms, labs, phis = [X], [moment(X, d)], [], [phiX]
for _ in range(8):
    best = None
    for k in KT:
        h = hit(X, d, k)
        if not h or h[0] <= 1e-9 or abs(h[1]) > 1:
            continue
        P = h[2]
        dphi = math.atan2(X[0] * P[1] - X[1] * P[0], X[0] * P[0] + X[1] * P[1])   # signed sweep X -> P, in (-pi, pi)
        if abs(phiX + dphi - 2 * k * AL) <= AL + 1e-12 and (best is None or h[0] < best[0][0]):
            best = (h, k, phiX + dphi)
    if best is None:
        break
    (lam, t, P), k, phiP = best
    d2 = reflect(d, k)
    p, p2 = moment(P, d), moment(P, d2)
    labs.append(label(p, p2))
    path.append(P); moms.append(p2); phis.append(phiP)
    X, d, phiX = P, d2, phiP
    if p2 <= 1e-12:
        break                                        # non-positive moment: the exit, here the return (Lemma lem:gate)
print('hits:', len(path) - 1, 'labels', [round(l, 3) for l in labs], 'moments', [round(p, 3) for p in moms],
      'angles/alpha', [round(f / AL, 2) for f in phis])
# pair 0 above 1/2: labels alternate between e + 2Z and 2Z (Definition def:pair, a = 0, b* = e)
for i, l in enumerate(labs):
    lat = E if i % 2 == 0 else 0.0
    assert abs(math.remainder(l - lat, 2)) < 1e-9, (i, l)
print('CONTROL (4): drawn labels alternate between e + 2Z and 2Z')
NH = 2                                               # drawn hits (the third sweeps past 2 pi on the cover)
path, moms, labs = path[:NH + 1], moms[:NH + 1], labs[:NH]
KD = range(0, 6)                                     # segments drawn: angles 0 .. 11 alpha < 2 pi, no overlap
fig, (ax, bx) = plt.subplots(1, 2, figsize=(5.8, 2.7), gridspec_kw={'width_ratios': [1.25, 1]})
R = 1 / math.sin(AL)
for j in range(-1, 12):
    ax.plot([0, 1.08 * R * math.cos(j * AL)], [0, 1.08 * R * math.sin(j * AL)], color='0.8', lw=0.4)
ax.add_patch(Circle((0, 0), CT, fc='none', ec='0.6', lw=0.5, ls='--'))
for k in KD:
    c, n, tg = seg(k)
    ax.plot([c[0] - tg[0], c[0] + tg[0]], [c[1] - tg[1], c[1] + tg[1]], color='k', lw=1.1)
    ax.text(1.12 * CT * n[0], 1.12 * CT * n[1], f'$S_{{{k}}}$', fontsize=6.5, ha='center', va='center')
ax.plot([0], [0], 'k.', ms=3)
ax.text(-0.15, -0.25, '$O$', fontsize=7)
xs, ys = zip(*path)
ax.plot(xs, ys, color='#c44e52', lw=0.9)
ax.plot([CT], [S0], 'o', color='#c44e52', ms=2.5)
ax.text(CT + 0.12, S0, '$s$', fontsize=7, va='center')
ax.set_aspect('equal')
ax.axis('off')
# right: the moment axis
top = max(moms + [U(max(labs) + 1)]) * 1.05
for i, (l, p, p2) in enumerate(zip(labs, moms[:-1], moms[1:])):
    yv = -i
    a, b = U(l - 1), U(l + 1)
    bx.plot([a, b], [yv, yv], color='#4c72b0', lw=3, solid_capstyle='butt', alpha=0.5)
    bx.plot([(a + b) / 2], [yv], '|', color='#4c72b0', ms=6)
    bx.add_patch(FancyArrowPatch((p, yv + 0.12), (p2, yv + 0.12), arrowstyle='->', mutation_scale=6, lw=0.6,
                                 connectionstyle='arc3,rad=-0.5', color='#c44e52'))
    lt = r'$\ell = e$' if abs(l - E) < 1e-9 else rf'$\ell = {round(l)}$'
    bx.text(-0.04 * top, yv, lt, fontsize=6.5, ha='right', va='center')
bx.axvline(0, color='0.5', lw=0.4)
bx.set_xlim(-0.22 * top, top)
bx.set_ylim(-len(labs) + 0.4, 0.8)
bx.set_yticks([])
bx.set_xlabel('moment $p$', fontsize=7, labelpad=1)
bx.tick_params(labelsize=6)
for sp in ('left', 'right', 'top'):
    bx.spines[sp].set_visible(False)
fig.tight_layout()
fig.savefig('figs/fig_unfold.pdf', bbox_inches='tight')
fig.savefig('figs/fig_unfold.png', dpi=220, bbox_inches='tight')
print('-> figs/fig_unfold.pdf, figs/fig_unfold.png')
