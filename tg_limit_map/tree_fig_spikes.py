"""[Deposit] Figure 7 (tree_spikes.pdf; fig_spikes.pdf in the paper): an illustration of Proposition 5.3(i), N_A(e^{-L})/(L log L) for three
random theta by the digit formula of Remark 5.6; control: its blocks against the exact rung map of Lemma 5.1, and a parity-swap
control. Paper: "The limit map of perpendicular beams in right triangles IV: the staying cells, generated and counted by one Farey
tree" (IV, in preparation). Research name: probes/s1164_tgIV_spikes_fig.py, copied verbatim except the path line (import _setup),
the output paths (figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_tree.py.

s1164 -- T_G IV referee C20 (user, option 1 after a first look, data/scratch/s1164/c20/): an ILLUSTRATION of Theorem 3(ii) /
Prop 5.3(i): N_A(e^{-L})/(L log L) against L for three random theta. One step of the rung map contributes a block of m_k rungs of
one length at once, so the ratio jumps and then decays like 1/(L log L); the largest blocks keep it from converging almost surely.
(The trimmed curve was drawn in the first look and left out: at L <= 3000 it sits up to ~30% from 4/pi^2, Remark 5.7's slow rate.)

PRIOR ART: probes/s1160_tg_count_rate.py (same instrument, statistics over 400 theta, no per-theta curve); IV has no such figure.
DATA: none (exact digits of theta = U/2^B, U from random.Random(1164), the seeds of the first look).
INSTRUMENT: the digit formula of IV Remark 5.6 ([TG-ODD-RUN]): N_A(eps) = sum_k c_k [2 beta_k > eps], c_k the odd-run counts.
CONTROL (asserted): (1) on each drawn theta, the steps of the digit formula with rung length > e^{-40} are, in order, the steps of the
  rung map of Lemma 5.1 iterated INDEPENDENTLY in exact rationals (theta_0, m_k, varpi_k): the same block sizes c_k = m_k, and log rung
  lengths within 0.02 (the digit formula reads beta_k off a truncated tail, as in s1160 -- exact counts at a fixed L can differ by a
  block whose length is within that of e^{-L}: seen at L = 40, 50 vs 49, development run); (2) FIRING: with the parity rule for c_k
  swapped, the block sizes differ from the rung map's on each theta.
Run: .venv/bin/python3.13 probes/s1164_tgIV_spikes_fig.py -> tex/tgtree/fig_spikes.pdf, data/scratch/s1164/fig_spikes.png
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import math
import os
import random
from fractions import Fraction as Fr

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

LMAX = 3000
B = int(3.2 * LMAX) + 200


def cf_digits(num, den, maxn):
    out = []
    while den and len(out) < maxn:
        a, r = divmod(num, den)
        out.append(a)
        num, den = den, r
    return out


def blocks(U, Lmax, swap=False):
    """(log(2 beta_k), c_k) for the steps with c_k > 0 (s1160_tg_count_rate.n_a_curve, thresholds kept per step)."""
    a = cf_digits(U, 1 << B, 10 ** 7)[1:]
    qm, q = 0, 1
    out = []
    for k in range(len(a) - 2):
        qn = a[k] * q + qm
        if math.log(qn) > Lmax + 5:
            break
        if q % 2 == 1:
            odd = (qm % 2 == 1) != swap
            c = (a[k] + 1) // 2 if odd else a[k] // 2
            if c:
                x = 1.0 / (a[k + 1] + 1.0 / (a[k + 2] + 0.5))
                lb = -(math.log(qn) + math.log1p((q / qn) * x)) + math.log(2)
                out.append((lb, c))
        qm, q = q, qn
    return out


def n_digits(bl, L):
    return sum(c for lb, c in bl if lb > -L)


def rungmap_steps(theta, L):
    """Lemma 5.1 in exact rationals: [(log(2 theta_k varpi_k), m_k)] while the rung length exceeds e^{-L}."""
    t = theta if theta < Fr(1, 2) else 1 - theta
    w, out = Fr(1), []
    while t != 0:
        m = math.floor(1 / (2 * t))
        ln = math.log(float(2 * t * w))
        if ln < -L:
            break
        out.append((ln, m))
        r = 1 / t - 2 * m
        w = w * (1 - 2 * m * t)
        y = 1 / r
        t = abs(y - round(y))
    return out


def agree(bl, rm):
    d = [b for b in bl if b[0] > rm[-1][0] - 1][:len(rm)]
    return len(d) == len(rm) and all(c == m and abs(x - y) < 0.02 for (x, c), (y, m) in zip(d, rm))


rng = random.Random(1164)
Us = [rng.getrandbits(B) | 1 for _ in range(3)]
BL = [blocks(U, LMAX) for U in Us]
# ---- controls
nst = 0
for U, bl in zip(Us, BL):
    rm = rungmap_steps(Fr(U, 1 << B), 40)
    assert agree(bl, rm), 'digit formula and rung map disagree'
    assert not agree(blocks(U, LMAX, swap=True), rm), 'control did not fire'
    nst += len(rm)
print(f'CONTROL (1): {nst} steps (rung length > e^-40) on 3 theta: digit blocks = exact rung-map blocks, log lengths within 0.02; '
      '(2) parity-swapped blocks differ on all 3')

Ls = np.linspace(20, LMAX, 1500)
fig, axs = plt.subplots(1, 3, figsize=(6.2, 2.1), sharey=True)
for i, (ax, bl) in enumerate(zip(axs, BL)):
    lb = np.array([b[0] for b in bl]); c = np.array([b[1] for b in bl])
    raw = np.array([c[lb > -L].sum() / (L * math.log(L)) for L in Ls])
    ax.plot(Ls, raw, lw=0.7, color='#2a6fb0')
    ax.axhline(4 / math.pi ** 2, color='k', lw=0.5, ls='--')
    Lk = np.maximum(-lb, 20.0); big = int(np.argmax(c / (Lk * np.log(Lk)))); Lb = -lb[big]   # the block with the largest jump
    ymax = 2.0
    pk = float(raw[Ls >= Lb][0]) if (Ls >= Lb).any() else 0
    ax.annotate(f'$m = {int(c[big])}$', xy=(Lb, min(pk, ymax * 0.97)), xytext=(Lb + 350, ymax * 0.85), fontsize=6.5,
                arrowprops=dict(arrowstyle='-', lw=0.4, color='0.3'))
    if pk > ymax:
        ax.text(Lb + 350, ymax * 0.72, f'(peak {pk:.1f})', fontsize=6, color='0.3')
    ax.set_ylim(0, ymax); ax.set_xlim(0, LMAX)
    ax.set_xticks([0, 1000, 2000, 3000]); ax.tick_params(labelsize=6.5)
    ax.set_xlabel('$L$', fontsize=7.5, labelpad=1)
    print(f'theta {i}: largest-jump block m = {int(c[big])} at L = {Lb:.0f}, peak ratio {pk:.2f}, ratio at L = {LMAX}: {raw[-1]:.3f}')
axs[0].set_ylabel(r'$N_A(e^{-L})/(L\log L)$', fontsize=7)
axs[0].text(LMAX * 0.98, 4 / math.pi ** 2 + 0.05, r'$4/\pi^2$', fontsize=6.5, ha='right', va='bottom')
fig.tight_layout(w_pad=0.6)
fig.savefig('figs/tree_spikes.pdf', bbox_inches='tight')
fig.savefig('figs/tree_spikes.png', dpi=220, bbox_inches='tight')
print('-> figs/tree_spikes.pdf, figs/tree_spikes.png')
