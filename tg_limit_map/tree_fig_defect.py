"""[Deposit] Figure 6 (tree_defect.pdf; fig_defect.pdf in the paper): the descent of Lemma 3.3(iii) for SSTR(B); controls on every word of
length <= 7 (Lemma 3.3(i) against the rules of Theorem 2.6(iii), the region rule, delta = 1 + a Upsilon(a/b) exact) and the
S/T-swap control. Paper: "The limit map of perpendicular beams in right triangles IV: the staying cells, generated and counted by
one Farey tree" (IV, in preparation). Research name: probes/s1164_tgIV_defect_fig.py, copied verbatim except the path line (import
_setup), the output paths (figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through
run_tree.py.

s1164 -- T_G IV referee C19 (user, option 1): the figure of Lemma 3.3 (the window defect): the descent of (a, b) in the cone
0 < a < b, split by b = 2a and b = 3a into the regions where the last letter of W is S, T, R (Lemma 3.3(iii)'s proof), one
descent path drawn from a cell to B = (1, 2), the defect delta written at each node; delta drops by b - a at each S step.

PRIOR ART: IV has no figure in Section 3 (figures 1-5 are in Sections 1-2; grep 'includegraphics' tex/tgtree -> fig_panel,
  fig_circle, fig_tree, fig_window, fig_farey). The descent/ECF reading is Lemma 3.3(iii) (s1163, audited
  audits/s1163_audit_ztail_constant.md); keeper probes/s1163_ztail_constant.py checks the recursion on all cells h <= 3000.
DATA: none needed (exact, a few words).
CONTROL (asserted, exact):
  (1) the example word W: (a, b, delta) by Lemma 3.3(i) (letters APPENDED, from B = (1, 2, 1)) equals the INDEPENDENT computation by
      Theorem 2.6(iii)'s rules (letters PREPENDED to B, ends and (tau, p); ell = 2(tau + p - 1), delta = a + b - ell/2), the
      transcription of probes/s1163_ztail_constant.py's cells();
  (2) the region rule (S if a < b < 2a, T if 2a < b < 3a, R if b > 3a) applied to (a, b) recovers W letter by letter from the end,
      ends at (1, 2) with delta = 1, and delta = 1 + a*Upsilon(a/b) with Upsilon in exact rationals;
  (3) the same check on every word of length <= 7 (3280 words);
  (4) FIRING: the rule with S and T swapped fails on most words of (3).
Run: .venv/bin/python3.13 probes/s1164_tgIV_defect_fig.py -> tex/tgtree/fig_defect.pdf, data/scratch/s1164/fig_defect.png
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import itertools
import os
import sys
from fractions import Fraction as Fr

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Polygon  # noqa: E402


def append_rec(w):
    """Lemma 3.3(i): (a, b, delta) of W(B), letters appended on the right."""
    a, b, d = 1, 2, 1
    for L in w:
        if L == 'R': a, b, d = a, b + 2 * a, d
        elif L == 'T': a, b, d = b, 2 * b + a, d
        else: a, b, d = b, 2 * b - a, d + b - a
    return a, b, d


def prepend_rules(w):
    """Theorem 2.6(iii) (transcription of s1163_ztail_constant.cells): ends of the edge and (tau, p), letters prepended to B."""
    (n0, m0), (n1, m1), t, p = (0, 1), (1, 1), 2, 1
    for L in reversed(w):
        if L == 'S':   (n0, m0), (n1, m1), t, p = (n0 + m0, m0), (n1 + m1, m1), t, p + t - 1
        elif L == 'R': (n0, m0), (n1, m1), t, p = (n0, 2 * n0 + m0), (n1, 2 * n1 + m1), t + 2 * p, p
        else:          (n0, m0), (n1, m1), t, p = (n0 + m0, 2 * n0 + m0), (n1 + m1, 2 * n1 + m1), t + 2 * p, t + p
    h0, h1, ell = n0 + m0, n1 + m1, 2 * (t + p - 1)
    return h0, h1, h0 + h1 - ell // 2


def descend(a, b, d, swap=False):
    """Lemma 3.3(iii)'s region rule; returns the path [(a, b, delta, letter removed)] down to (1, 2), or None if it breaks."""
    path, word = [(a, b, d, None)], []
    while (a, b) != (1, 2):
        if a < b < 2 * a:   L = 'T' if swap else 'S'
        elif 2 * a < b < 3 * a: L = 'S' if swap else 'T'
        elif b > 3 * a:     L = 'R'
        else: return None, None
        if L == 'S': a, b, d = 2 * a - b, a, d - (b - a)
        elif L == 'T': a, b = b - 2 * a, a
        else: a, b = a, b - 2 * a
        if a <= 0 or b <= a: return None, None
        word.append(L); path.append((a, b, d, L))
    return path, ''.join(reversed(word))


def upsilon_exact(z):
    """Upsilon(z) of IV Section 3, exact rationals (finite ECF orbit for rational z with odd numerator + denominator)."""
    tot, Pi = Fr(0), Fr(1)
    while z != 0:
        y = 1 / z; n = 2 * int((y + 1) // 2)          # the even integer with |1/z - n| < 1
        if abs(y - n) >= 1: n += 2 if y > n else -2
        zn = abs(y - n)
        if y < n: tot += Pi - Pi * zn
        Pi *= zn; z = zn
    return tot


def check(w, swap=False):
    a, b, d = append_rec(w)
    if prepend_rules(w) != (a, b, d): return False
    path, back = descend(a, b, d, swap)
    return path is not None and back == w and path[-1][2] == 1 and d == 1 + a * upsilon_exact(Fr(a, b))


# ---- controls (3), (4)
words = [''.join(t) for n in range(8) for t in itertools.product('SRT', repeat=n)]
ok = sum(check(w) for w in words)
assert ok == len(words), (ok, len(words))
fired = sum(not check(w, swap=True) for w in words)
assert fired > len(words) // 2, fired
print(f'CONTROL (1)-(3): {ok}/{len(words)} words (length <= 7): append = prepend rules, region rule recovers W, delta = 1 + a*Upsilon(a/b)')
print(f'CONTROL (4) fires: S/T swapped fails on {fired}/{len(words)} words')

# ---- the example (smallest b with all three letters and two S steps: SSTR, b = 19)
EX = 'SSTR'
a, b, d = append_rec(EX)
assert check(EX)
path, _ = descend(a, b, d)
print(f'example W = {EX}: (a, b, delta) = ({a}, {b}, {d}); path ' + ' -> '.join(f'({x},{y};{z})' for x, y, z, _ in path))

fig, ax = plt.subplots(figsize=(3.6, 3.6))
AM, BM = 5.2, 20.5
reg = {'S': [(0, 0), (AM, AM), (AM, 2 * AM)], 'T': [(0, 0), (AM, 2 * AM), (AM, 3 * AM)], 'R': [(0, 0), (AM, 3 * AM), (AM, BM), (0, BM)]}
colr = {'S': '#f6dede', 'T': '#e6eef8', 'R': '#eef6e6'}
for L, P in reg.items():
    ax.add_patch(Polygon(P, closed=True, fc=colr[L], ec='none', zorder=0))
for k, nm in ((1, '$b = a$'), (2, '$b = 2a$'), (3, '$b = 3a$')):
    ax.plot([0, AM], [0, k * AM], color='0.45', lw=0.6, zorder=1)
    ax.text(AM - 0.05, k * AM - 0.3, nm, fontsize=6.5, ha='right', va='top', color='0.3')
ax.text(5.1, 6.1, 'last letter $S$', fontsize=7, ha='right', va='center', color='#a33')
ax.text(5.1, 12.0, 'last letter $T$', fontsize=7, ha='right', va='center', color='#246')
ax.text(0.25, 19.3, 'last letter $R$', fontsize=7, ha='left', va='center', color='#363')
for (x0, y0, d0, _), (x1, y1, d1, L) in zip(path, path[1:]):
    c = '#a33' if L == 'S' else '0.15'
    ax.annotate('', xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle='->', lw=0.8, color=c, shrinkA=3, shrinkB=3), zorder=3)
    if L == 'S':
        ax.text((x0 + x1) / 2 + 0.1, (y0 + y1) / 2 - 0.25, f'remove {L}', fontsize=6, ha='left', va='top', color=c, zorder=4)
    else:
        ax.text((x0 + x1) / 2 - 0.12, (y0 + y1) / 2, f'remove {L}', fontsize=6, ha='right', va='center', color=c, zorder=4)
for x, y, dd, _ in path:
    ax.plot([x], [y], 'o', ms=3, color='k', zorder=5)
    ax.text(x - 0.12, y + 0.15, f'$({x}, {y})$, $\\delta = {dd}$', fontsize=6.5, ha='right', va='bottom', zorder=5)
ax.set_xlim(0, AM); ax.set_ylim(0, BM)
ax.set_xticks(range(0, 6)); ax.set_yticks(range(0, 21, 5))
ax.set_xlabel('$a$', fontsize=8, labelpad=1); ax.set_ylabel('$b$', fontsize=8, labelpad=1)
ax.tick_params(labelsize=6.5)
fig.tight_layout()
fig.savefig('figs/tree_defect.pdf', bbox_inches='tight')
fig.savefig('figs/tree_defect.png', dpi=220, bbox_inches='tight')
print('-> figs/tree_defect.pdf, figs/tree_defect.png')
