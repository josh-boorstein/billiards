"""[Deposit] Figure 2 (tree_circle.pdf; fig_circle.pdf in the paper): the proof of Lemma 2.1 for one launch, computed exactly, with the check
on every launch of Z tested and its control. Paper: "The limit map of perpendicular beams in right triangles IV: the staying
cells, generated and counted by one Farey tree" (IV, in preparation). Research name: probes/s1158_tgIV_circle_fig.py, copied
verbatim except the path line (import _setup), the output paths (figs/ under tg_limit_map/; no copy into the paper's source tree)
and this paragraph. Run through run_tree.py.

s1158 — T_G IV referee R11 (user, option 1): the figure for the proof of Lemma 2.1 (tree:zone), reused in §2.5 (tokens).
One staying launch above 1/2, computed exactly at one fibre X: its orbit on the circle eta in [0, X) against the step j (the
rotation eta -> eta + 1 mod X), with the arc [X - 1, X) = A_1 u A_2 (tokens U, D; u := X - eta in (1/2, 1] and (0, 1/2]) and
the rest A_0 = [0, X - 1) (token Z); the counter n_j above. In the style of T_G II Fig. 2(a) (the same mechanism below 1/2).
WALK (the proof's own description, written here independently): eta_{-1} := eta_0 - 1 + X, eta_0 = v/2; each step adds 1
  modulo X; n starts at 0 and changes by 0, +1, -1 at a visit x_j in A_0, A_1, A_2; the orbit closes at the first visit to A_2
  with n = 0, at hit 2N + 2.
CONTROL (asserted): (1) the arc visits from eta_{-1} on are u_0, u_0 + theta, ... (mod 1, in (0, 1]) with u_0 = 1 - v/2 — the
  Aaronson-Keane walk at theta = {X}; (2) the closing hit 2N + 2 equals 2 p_X(u_0) (Lemma 2.1) AND the exact T_G orbit's
  closing hit engine/tg_atlas.ell_point(e, s) — an independent implementation of the map; (3) the orbit stays (n_j >= 0).
  Firing control: the wrong dictionary u_0 := v/2 must break (1)-(2) on every launch of the grid.
PRIOR ART: T_G II Fig. 2(a) (probes of s1065/T_G II; below 1/2, phase against step); T_G IV has no figure of this circle.
DATA: none (one orbit, exact).
Run: .venv/bin/python3.13 probes/s1158_tgIV_circle_fig.py -> tex/tgtree/fig_circle.pdf, data/scratch/s1158/fig_circle.png
"""
import sys, resource
resource.setrlimit(resource.RLIMIT_AS, (3 * 2**30, 3 * 2**30))
from fractions import Fraction as Fr
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt
import tg_atlas

HALF = Fr(1, 2)
def frac1(x):                       # representative in (0, 1]
    y = x - (x.numerator // x.denominator)
    return y if y != 0 else Fr(1)

def eta_walk(X, v, cap=6000):
    eta0 = v / 2
    etas = [eta0 - 1 + X]           # eta_{-1}
    e = eta0; n = 0; ns = []; visits = []
    for j in range(cap):
        etas.append(e)
        if e >= X - 1:              # on the arc
            u = X - e; visits.append(u)
            if e < X - HALF:        # A_1, u in (1/2, 1]
                n += 1
            else:                   # A_2
                if n == 0:
                    ns.append(n); return etas, ns, visits, j          # closing visit x_N, N = j
                n -= 1
        ns.append(n)
        e = e + 1
        if e >= X: e -= X
    raise RuntimeError('cap')

def ak(X, u0, cap=6000):              # the walk of A(theta), theta = {X}; returns tau, p_X(u0)
    th = frac1(X) if frac1(X) != 1 else Fr(0)
    u = u0; S = 0; us = []
    for n in range(1, cap):
        us.append(u)
        S += -1 if u <= HALF else 1
        if S == 0:
            tau = n; x = u0 + (tau - 1) * X
            p = -((-(x - HALF)) // 1)            # ceil(x - 1/2): u0 + (tau-1) X - p in (0, 1/2]
            assert 0 < x - p <= HALF
            return tau, p, us
        u = frac1(u + th)
    raise RuntimeError('cap')

def check(X, v):
    e, s = 2 - 1 / X, 1 - (1 - v) / X
    u0 = 1 - v / 2
    try:
        etas, ns, visits, N = eta_walk(X, v)
    except RuntimeError:                         # no return within the cap: the AK walk and T_G must agree
        try:
            ak(X, u0); return dict(ok=False, nonret=True)
        except RuntimeError:
            return dict(ok=tg_atlas.ell_point(e, s, 13000) == 0, nonret=True)
    tau, p, us = ak(X, u0)
    ok1 = [X - etas[0]] + visits == us   # from eta_{-1} on (its u is u_0; n = sigma - 1 counts it), the tau visits are u_0..u_{tau-1}
    ell = 2 * N + 2
    ell_T = tg_atlas.ell_point(e, s, 13000)
    return dict(nonret=False, e=e, s=s, etas=etas, ns=ns, visits=visits, N=N, tau=tau, p=p, ell=ell, ell_T=ell_T,
                ok=(ok1 and ell == 2 * p == ell_T and min(ns) >= 0))

# the shown launch: X in (2, 3) so one or two Z-moves separate visits; the first with tau = 6, N <= 14 and every eta_j
# at least 1/20 from the band edges 0, X - 1, X - 1/2 (a generic-looking orbit), on a coarse grid
shown = None; nchk = nnon = 0
for Xn in range(21, 30):
    X = Fr(Xn, 10) + Fr(1, 97)
    for vn in range(1, 20):
        v = Fr(vn, 20) + Fr(1, 991)
        r = check(X, v)
        assert r['ok'], (X, v, r)
        nchk += 1; nnon += r['nonret']
        if r['nonret']: continue
        clear = min(min(abs(x - c) for c in (0, X - 1, X - HALF, X)) for x in r['etas']) >= Fr(1, 20)   # legible: no point near a band edge
        if shown is None and r['tau'] == 6 and r['N'] <= 14 and clear:
            shown = (X, v, r)
assert shown is not None
X, v, r = shown
print(f'CONTROL: {nchk} launches of Z (X in (2.1, 3), v grid): {nchk - nnon} return, visits = AK walk, ell = 2N + 2 = 2 p_X(u0) = T_G ell_point, all stay; {nnon} non-returning in both walks and in T_G')
print(f'shown: X = {X}, v = {v}, theta = {frac1(X)}, tau = {r["tau"]}, ell = {r["ell"]}, (e, s) = ({float(r["e"]):.5f}, {float(r["s"]):.5f})')
# firing control: the wrong dictionary u_0 := v/2 (instead of 1 - v/2) must break the agreement of the visits and of ell
fired = tested = 0
for Xn in range(21, 30):
    X_ = Fr(Xn, 10) + Fr(1, 97)
    for vn in range(1, 20):
        v_ = Fr(vn, 20) + Fr(1, 991)
        etas_, ns_, visits_, N_ = eta_walk(X_, v_)
        try:
            tau_, p_, us_ = ak(X_, v_ / 2)
            bad = ([X_ - etas_[0]] + visits_ != us_) or (2 * N_ + 2 != 2 * p_)
        except (RuntimeError, AssertionError):          # no return, or the last point not in (0, 1/2]
            bad = True
        tested += 1; fired += bad
assert fired == tested, (fired, tested)
print(f'CONTROL fires: wrong start u_0 = v/2 breaks the agreement on {fired}/{tested} launches')

# ---- figure
etas, ns, N = r['etas'], r['ns'], r['N']
fx = float(X)
fig, (axn, ax) = plt.subplots(2, 1, figsize=(5.0, 3.1), sharex=True, gridspec_kw={'height_ratios': [1, 3.2], 'hspace': 0.08})
js = list(range(-1, N + 1))
ax.axhspan(0, fx - 1, color='#eeeeee', lw=0); ax.axhspan(fx - 1, fx - 0.5, color='#d6e6f8', lw=0)
ax.axhspan(fx - 0.5, fx, color='#f8e2cf', lw=0)
for j in range(len(etas) - 1):
    a, b = float(etas[j]), float(etas[j + 1])
    if b > a:
        ax.plot([js[j], js[j + 1]], [a, b], color='k', lw=0.6)
    else:                                        # the wrap eta -> eta + 1 - X
        ax.plot([js[j], js[j + 1]], [a, b], color='k', lw=0.6, ls='--')
ax.plot(js[1:], [float(x) for x in etas[1:]], 'o', ms=2.6, color='k')
ax.plot([-1], [float(etas[0])], 'o', ms=2.8, mfc='white', mec='k', mew=0.6)
ax.plot([N], [float(etas[-1])], 's', ms=4, mfc='none', mec='#c0392b', mew=0.9)
k = 0
for j, x in zip(js, etas):
    if x >= X - 1 and j < N:
        ax.annotate(f'$u_{k}$', (j, float(x)), xytext=(2, -7), textcoords='offset points', fontsize=6); k += 1
ax.annotate('close', (N, float(etas[-1])), xytext=(-24, -9), textcoords='offset points', fontsize=6, color='#c0392b')
ax.text(N + 0.55, (fx - 1) / 2, r'$A_0$', fontsize=6.5, va='center')
ax.text(N + 0.55, fx - 0.75, r'$A_1$', fontsize=6.5, va='center')
ax.text(N + 0.55, fx - 0.25, r'$A_2$', fontsize=6.5, va='center')
ax.set_xlim(-1.5, N + 0.5); ax.set_ylim(0, fx)
ax.set_yticks([0, fx - 1, fx - 0.5, fx]); ax.set_yticklabels(['$0$', '$X-1$', r'$X-\frac{1}{2}$', '$X$'])
ax.set_xticks(js); ax.set_xticklabels([str(j) for j in js])
ax.tick_params(labelsize=6.5); ax.set_xlabel('$j$', fontsize=8, labelpad=1); ax.set_ylabel(r'$\eta_j$', fontsize=8, labelpad=1)
axn.step(js[1:], ns, where='post', color='k', lw=0.7)
axn.plot(js[1:], ns, 'o', ms=2, color='k')
axn.set_ylim(-0.5, max(ns) + 0.7); axn.set_yticks(range(0, max(ns) + 1))
axn.tick_params(labelsize=6.5); axn.set_ylabel('$n_j$', fontsize=8, labelpad=1)
fig.savefig('figs/tree_circle.pdf', bbox_inches='tight')
fig.savefig('figs/tree_circle.png', dpi=220, bbox_inches='tight')
print('-> figs/tree_circle.pdf, figs/tree_circle.png')
