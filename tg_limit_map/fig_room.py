"""[Deposit] Figure 2 of II (fig_room.pdf): one room -- Lemma 3.1 at G' = 2/13 and the arc removal at theta = 1/4, computed exactly, with its
asserts. Paper II: "The limit map of perpendicular beams in right triangles II: rooms and the Aaronson--Keane walk". Research
name: probes/s1094_fig_room.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under tg_limit_map/; no
copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1094 (T_G II referee A R14 (a), user): one room's mechanism, two panels, for `tex/tgr` §3.

(a) Lemma `lem:firstpairAK` (i)-(iii) at G' = 2/13 (theta = {1/(2G')} = {13/4} = 1/4), start of height 0 and phase
    x0 = 1/78 in [0, G'): the F-orbit (a step up then a step down) drawn as phase x against the F-step index, over the
    three bands [0, G') (height +1), [G', 2G') (height -1), [2G', 1) (drift -2G', height kept); the height on top. The
    visits to [0, 2G') are the Aaronson-Keane walk of the rotation by theta; the orbit lands in [1 - G', 1) at the
    reflection of its start in its cell of A(theta) (v = 11/12 in the cell [1/2, 1) lands at 7/12).
(b) The arc removal in the proof of Lemma `lem:ralston` (R2) at theta = 1/4: the circle (0, 1] with A_- = (1/2 - theta, 1/2],
    A_+ = (1 - theta, 1] collapsed to points; what remains, rescaled, is the walk at theta' = theta/(1 - 2theta) = 1/2.

ASSERTS (exact rationals):
 (1) every F-step equals the composite of T^+ then T^- computed from the definition (label c in (mu + eps)G' + Z with
     y - c in [-1/2, 1/2), y' = y - 2c), at y = z - 1/2 + G', z = h + x;
 (2) the heights at the visits are the walk S_i(u0), u0 = x0/(2G') + 1/2, and the number of visits is tau_theta(u0);
 (3) the landing satisfies (x_land - 1 + G')/G' = 2u_{tau-1}, and this is the reflection of v = 1 - x0/G' in its cell of A(theta),
     the cell found by scanning the walk's word on a grid of step 1/1680;
 (4) arc removal: for 600 grid points u of C = (0, 1/2 - theta] U (1/2, 1 - theta], the first return of u -> u + theta to C,
     read through the collapse and rescaled by 1/(1 - 2theta), is the rotation by theta'.
Not a measurement; a figure only, no claim registered.
Usage: python probes/s1094_fig_room.py -> probes/figs/s1094_room.{pdf,png}, copied to tex/tgr/fig_room.pdf
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import os
import shutil
from fractions import Fraction as Fr
from math import floor

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.size'] = 9.5
matplotlib.rcParams['mathtext.fontset'] = 'stix'
matplotlib.rcParams['font.family'] = 'STIXGeneral'
import matplotlib.pyplot as plt

INK, INK2 = '#0b0b0b', '#52514e'
BLUE, ORANGE, GREY = '#cde2fb', '#f6c3a9', '#e6e5e1'
HATCH = '#b9b7b0'

GP = Fr(2, 13)
TH = (1 / (2 * GP)) % 1
X0 = Fr(1, 78)
HALF = Fr(1, 2)


def F_step(h, x):
    if x < GP:
        return h + 1, x + 1 - 2 * GP
    if x < 2 * GP:
        return h - 1, x + 1 - 2 * GP
    return h, x - 2 * GP


def T_eps(mu, y, eps, G):
    """T^eps of the paper: label c in (mu + eps)G + Z with y - c in [-1/2, 1/2)."""
    base = (mu + eps) * G
    n = floor(y - base + HALF)
    c = base + n
    assert -HALF <= y - c < HALF
    return mu + eps, y - 2 * c


def walk(th, u0, cap=None):
    """AK walk from u0 in (1/2, 1]: returns (tau, [u_0..u_{tau-1}], word) or None if no return in one period."""
    cap = cap or 2 * Fr(th).denominator + 4
    u, S, us, word = u0, 0, [], []
    for _ in range(cap):
        if u in (HALF, Fr(1)) and us:
            return 'cut'
        f = 1 if u > HALF else -1
        us.append(u); word.append(f); S += f
        if S == 0:
            return len(us), us, tuple(word)
        u = (u + th) % 1
        if u == 0:
            u = Fr(1)
    return None


def orbit():
    h, x = 0, X0
    pts = [(0, h, x)]
    for n in range(1, 40):
        y = h + x - HALF + GP
        mu1, y1 = T_eps(0, y, +1, GP)
        mu2, y2 = T_eps(mu1, y1, -1, GP)
        h2, x2 = F_step(h, x)
        z2 = y2 + HALF - GP
        assert mu2 == 0 and z2 == h2 + x2, (n, z2, h2, x2)          # (1)
        h, x = h2, x2
        pts.append((n, h, x))
        if h == 0:
            return pts
    raise AssertionError('no landing')


def check(pts):
    u0 = X0 / (2 * GP) + HALF
    tau, us, word = walk(TH, u0)
    visits = [(n, h, x) for (n, h, x) in pts[:-1] if x < 2 * GP]
    assert len(visits) == tau                                         # (2)
    S = 0
    for (n, h, x), f in zip(visits, word):
        assert h == S
        S += f
    xland = pts[-1][2]
    assert 1 - GP <= xland < 1
    psi = (xland - 1 + GP) / GP
    assert psi == 2 * us[-1]                                          # (3)
    v = 1 - X0 / GP
    grid = [Fr(k, 1680) for k in range(1, 1680)]
    wv = walk(TH, 1 - v / 2)[2]
    inside = [g for g in grid if (lambda r: r not in (None, 'cut') and r[2] == wv)(walk(TH, 1 - g / 2))]
    lo, hi = min(inside) - Fr(1, 1680), max(inside) + Fr(1, 1680)
    assert psi == lo + hi - v, (lo, hi, v, psi)
    return u0, tau, v, psi, (lo, hi), visits


def check_collapse():
    thp = TH / (1 - 2 * TH)
    def coll(u):                     # collapse pi, then rescale
        return (u if u <= HALF - TH else u - TH) / (1 - 2 * TH)
    def inC(u):
        return (0 < u <= HALF - TH) or (HALF < u <= 1 - TH)
    for k in range(1, 601):
        u = Fr(k, 601) * (1 - 2 * TH)
        u = u if u <= HALF - TH else u + TH                           # a point of C
        assert inC(u)
        w = (u + TH) % 1 or Fr(1)
        while not inC(w):
            w = (w + TH) % 1 or Fr(1)
        assert (coll(w) - coll(u) - thp) % 1 == 0                     # (4)
    return thp


def draw(pts, info, thp):
    u0, tau, v, psi, cell, visits = info
    fig = plt.figure(figsize=(6.6, 3.15))
    # ---- panel (a)
    axh = fig.add_axes([0.07, 0.80, 0.50, 0.14])
    ax = fig.add_axes([0.07, 0.14, 0.50, 0.62], sharex=axh)
    N = pts[-1][0]
    for lo, hi, col, lab in [(0, GP, BLUE, r'$+1$'), (GP, 2 * GP, ORANGE, r'$-1$'), (2 * GP, 1, GREY, r'$0$')]:
        ax.axhspan(float(lo), float(hi), color=col, lw=0, zorder=0)
        ax.text(N + 0.35, float((lo + hi) / 2), lab, va='center', ha='left', fontsize=9, color=INK2)
    ax.axhspan(float(1 - GP), 1.0, facecolor='none', edgecolor=HATCH, hatch='////', lw=0, zorder=0.5)
    xs = [n for n, _, _ in pts]; ys = [float(x) for _, _, x in pts]
    ax.plot(xs, ys, color=INK2, lw=0.8, zorder=1)
    for (n, h, x) in pts:
        vis = x < 2 * GP and n < N
        ax.plot(n, float(x), 'o', ms=4.2 if vis else 3.0, mfc=INK if vis else 'white', mec=INK, mew=0.8, zorder=2)
    for i, (n, h, x) in enumerate(visits):
        ax.annotate(r'$\omega_{%d}$' % i, (n, float(x)), xytext=(4, -9), textcoords='offset points', fontsize=8.5)
    ax.annotate('landing', (N, float(pts[-1][2])), xytext=(-40, -12), textcoords='offset points', fontsize=8.5,
                arrowprops=dict(arrowstyle='-', lw=0.6, color=INK2))
    ax.set_xlim(-0.4, N + 1.3); ax.set_ylim(0, 1)
    ax.set_yticks([0, float(GP), float(2 * GP), float(1 - GP), 1])
    ax.set_yticklabels(['$0$', "$G'$", "$2G'$", "$1-G'$", '$1$'])
    ax.set_xticks(range(0, N + 1, 2))
    ax.set_xlabel(r'step of $F$'); ax.set_ylabel('phase $x$', labelpad=1)
    hs = [h for _, h, _ in pts]
    axh.step(xs, hs, where='post', color=INK, lw=1.0)
    axh.set_ylim(-0.3, max(hs) + 0.5); axh.set_yticks(range(0, max(hs) + 1))
    axh.set_ylabel('$h$', rotation=0, labelpad=6)
    plt.setp(axh.get_xticklabels(), visible=False)
    axh.set_title(r"(a) one room at $G' = \frac{2}{13}$: visits rotate by $\theta = \frac{1}{4}$", fontsize=9.5, loc='left')
    for a in (ax, axh):
        for sp in ('top', 'right'):
            a.spines[sp].set_visible(False)
    # ---- panel (b)
    bx = fig.add_axes([0.66, 0.14, 0.32, 0.80]); bx.set_xlim(-0.05, 1.08); bx.set_ylim(0, 1); bx.axis('off')
    bx.set_title(r"(b) (R2) at $\theta = \frac{1}{4}$", fontsize=9.5, loc='left')
    yt, yb, hgt = 0.66, 0.24, 0.09
    segs = [(0, HALF - TH, ORANGE, r'$-1$'), (HALF - TH, HALF, None, r'$A_-$'), (HALF, 1 - TH, BLUE, r'$+1$'),
            (1 - TH, 1, None, r'$A_+$')]
    for lo, hi, col, lab in segs:
        if col:
            bx.add_patch(plt.Rectangle((float(lo), yt), float(hi - lo), hgt, color=col, lw=0))
        else:
            bx.add_patch(plt.Rectangle((float(lo), yt), float(hi - lo), hgt, facecolor='none', edgecolor=HATCH,
                                       hatch='////', lw=0))
        bx.text(float((lo + hi) / 2), yt + hgt + 0.03, lab, ha='center', fontsize=8.5)
    bx.add_patch(plt.Rectangle((0, yt), 1, hgt, fill=False, ec=INK, lw=0.7))
    for t, lab in [(0, '$0$'), (HALF, r'$\frac{1}{2}$'), (1, '$1$')]:
        bx.text(float(t), yt - 0.05, lab, ha='center', va='top', fontsize=8.5)
    bx.text(-0.04, yt + hgt / 2, r'$u$', ha='right', va='center', fontsize=9)
    # collapsed bar, rescaled to [0, 1]: pieces (0, 1/2) and (1/2, 1)
    for lo, hi, col in [(0, HALF, ORANGE), (HALF, 1, BLUE)]:   # blue = +1, orange = -1, as in panel (a)
        bx.add_patch(plt.Rectangle((float(lo), yb), float(hi - lo), hgt, color=col, lw=0))
    bx.add_patch(plt.Rectangle((0, yb), 1, hgt, fill=False, ec=INK, lw=0.7))
    bx.text(-0.04, yb + hgt / 2, r"$u'$", ha='right', va='center', fontsize=9)
    for a_top, a_bot in [(0, 0), (HALF - TH, HALF), (HALF, HALF), (1 - TH, 1)]:
        bx.plot([float(a_top), float(a_bot)], [yt, yb + hgt], color=INK2, lw=0.6, ls=(0, (2, 2)))
    bx.plot([float(1 - TH), 1.0], [yt, yb + hgt], color=INK2, lw=0.6, ls=(0, (2, 2)))
    bx.text(0.5, yb - 0.06, r"rotation by $\theta' = \theta/(1-2\theta) = \frac{1}{2}$", ha='center', va='top', fontsize=8.5)
    bx.text(0.5, 0.995, r'$A_\pm$ collapsed; starts in $A_+$: the rung', ha='center', va='top', fontsize=8.5)
    for ext in ('pdf', 'png'):
        fig.savefig(f'figs/fig_room.{ext}', dpi=200)


if __name__ == '__main__':
    pts = orbit()
    info = check(pts)
    thp = check_collapse()
    assert thp == HALF
    u0, tau, v, psi, cell, visits = info
    print(f'G\'={GP} theta={TH} x0={X0} u0={u0} tau={tau} N={pts[-1][0]} v={v} cell={cell} psi={psi} theta\'={thp}')
    draw(pts, info, thp)
    print('ALL_OK')
