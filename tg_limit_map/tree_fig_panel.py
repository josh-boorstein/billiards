"""[Deposit] Figure 1 (tree_panel.pdf; fig_panel.pdf in the paper): every staying cell of the panel in (G, s), the tree cells W(B) above 1/2
and the cells of Theorem 2 below; asserted against the exact atlas (tg_atlas) and with the parity-reversed control. Paper: "The
limit map of perpendicular beams in right triangles IV: the staying cells, generated and counted by one Farey tree" (IV, in
preparation). Research name: probes/s1162_tgIV_panel_fig.py, copied verbatim except the path line (import _setup), the output
paths (figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_tree.py.

s1162 -- T_G IV referee B15(a) (user: do the B15 figure): ONE whole-panel figure of Theorems 1 and 2 in (G, s), for the introduction.
  Z (G > 1/2, s > 2G - 1) with the tree cells W(B), |W| <= DEPTH_Z; the window strip 1/4 < G < 1/2 with the cells J^{-1}(X) of
  Theorem 2(i) (cases (a)-(c)), |W| <= DEPTH_W; the ladder cell L_1 = {4G - 1 < s < 4G}; everything else white (it climbs to level 2).
CELLS: B, F, F*, the panel maps S, R, T = C o S and J exactly as probes/s1158_tgIV_window_fig.py (T_G IV §2), exact Fractions.
PRE-REGISTERED CONTROL (asserted; written before the first run):
  (1) COMPLETENESS at small closing hit: the staying (|k1| <= 1 along the orbit) closed cells of the exact atlas engine/tg_atlas.atlas
      on the whole panel 0 < e < 2 with ell <= ELL are EXACTLY Theorems 1-2's cells with ell <= ELL (same polygons after dropping
      collinear vertices, same ell), L_1 included; the predicted set is enumerated by ell, not depth (every letter raises ell by >= 2).
      POST-RUN (disclosed): first run at ELL = 10 passed on only 8 cells; raised to ELL = 20 (registered before that run).
  (2) FIRING: with the window parity rule reversed (W(F) for #T odd, W(F*) for #T even) the equality in (1) must FAIL.
PRIOR ART: IV's figures are fig:circle (staying zone above 1/2 in polar view), fig:tree (Z only, probes/s1069_tg2_tree_fig.py),
  fig:window (strip only, probes/s1158_tgIV_window_fig.py), fig:farey; no figure shows the whole panel (referee B15(a)).
DATA: tg_atlas recomputed in-process; no store field.
Run: .venv/bin/python3.13 probes/s1162_tgIV_panel_fig.py -> tex/tgtree/fig_panel.pdf, data/scratch/s1162/fig_panel.png
"""
import itertools
import os
import resource
import sys
from fractions import Fraction as Fr

resource.setrlimit(resource.RLIMIT_AS, (3 * 2**30, 3 * 2**30))
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import matplotlib  # noqa: E402
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import colors  # noqa: E402
from matplotlib.patches import Patch, Polygon  # noqa: E402

import tg_atlas  # noqa: E402


def Rm(v): e, s = v; return ((3 * e - 2) / (2 * e - 1), (2 * e + s - 2) / (2 * e - 1))
def Sm(v): e, s = v; return ((4 - e) / (3 - e), (s - e + 2) / (3 - e))
def Cm(v): e, s = v; return ((5 * e - 6) / (4 * e - 5), (e - s) / (4 * e - 5))
def Tm(v): return Cm(Sm(v))


PM = {'S': Sm, 'R': Rm, 'T': Tm}
NU = {'S': lambda t, p: (t, p + t - 1), 'R': lambda t, p: (t + 2 * p, p), 'T': lambda t, p: (t + 2 * p, t + p)}
B = [(Fr(1), Fr(0)), (Fr(4, 3), Fr(1, 3)), (Fr(3, 2), Fr(1)), (Fr(4, 3), Fr(1))]
F = [(Fr(1), Fr(0)), (Fr(5, 4), Fr(1, 4)), (Fr(4, 3), Fr(2, 3)), (Fr(5, 4), Fr(3, 4))]
FS = [(Fr(4, 3), Fr(2, 3)), (Fr(7, 5), Fr(3, 5)), (Fr(3, 2), Fr(1)), (Fr(7, 5), Fr(1))]
L1 = [(Fr(0), Fr(0)), (Fr(1, 2), Fr(0)), (Fr(1), Fr(1)), (Fr(1, 2), Fr(1))]          # in (e, s): 2e - 1 < s < 2e
def Jinv(v): e, s = v; return (2 - e, 2 - e - s)


def apply(w, P):
    for L in reversed(w):
        P = [PM[L](v) for v in P]
    return P


def ellB(w):
    tp = (2, 1)
    for L in reversed(w):
        tp = NU[L](*tp)
    return 2 * (tp[0] + tp[1] - 1)


def window_cells(depth, reverse=False):
    out = []
    for n in range(depth + 1):
        for t in itertools.product('SRT', repeat=n):
            w = ''.join(t)
            if 'S' in w:
                if w[:w.index('S')].count('T') % 2 == 1:
                    out.append(('a', w, [Jinv(v) for v in apply(w, B)], ellB(w) + 2))
            else:
                even = w.count('T') % 2 == 0
                X = (F if even else FS) if not reverse else (FS if even else F)
                out.append(('b' if X is F else 'c', w, [Jinv(v) for v in apply(w, X)], ellB(w) + 2))
    return out


DEPTH_Z, DEPTH_W = 4, 3
tree = [('z', ''.join(t), apply(''.join(t), B), ellB(''.join(t)))
        for n in range(DEPTH_Z + 1) for t in itertools.product('SRT', repeat=n)]
win = window_cells(DEPTH_W)
drawn = tree + win + [('L', 'L1', L1, 2)]


def reduce(P):
    P = list(P)
    changed = True
    while changed and len(P) > 3:
        changed = False
        for i in range(len(P)):
            a, b, c = P[i - 1], P[i], P[(i + 1) % len(P)]
            if (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) == 0:
                P.pop(i)
                changed = True
                break
    return frozenset(P)


# ---- CONTROL (1): completeness at ell <= ELL against the exact atlas on the whole panel
ELL = 20


def predicted(ell_max, reverse=False):
    out, stack = [('L', 'L1', L1, 2)], ['']
    while stack:
        w = stack.pop()
        lz = ellB(w)
        if lz > ell_max:
            continue
        out.append(('z', w, apply(w, B), lz))
        if 'S' in w:
            if w[:w.index('S')].count('T') % 2 == 1:
                out.append(('a', w, [Jinv(v) for v in apply(w, B)], lz + 2))
        else:
            even = w.count('T') % 2 == 0
            X = (F if even else FS) if not reverse else (FS if even else F)
            out.append(('b', w, [Jinv(v) for v in apply(w, X)], lz + 2))
        stack += [L + w for L in 'SRT']
    return {(reduce(P), l) for _, _, P, l in out if l <= ell_max}

atl = tg_atlas.atlas(Fr(0), Fr(2), Lmax=ELL + 2, amin=Fr(1, 10**12))
stay = {(reduce(c['poly']), c['ell']) for c in atl
        if c['kind'] == 'closed' and c['ell'] <= ELL and all(abs(k1) <= 1 for k1, _ in c['word'])}
mine = predicted(ELL)
assert stay == mine, (len(stay), len(mine), len(stay - mine), len(mine - stay))
print(f'CONTROL (1): {len(stay)} staying atlas cells with ell <= {ELL} = Theorems 1-2 cells with ell <= {ELL} (L_1 included)')
# ---- CONTROL (2): parity reversed must fail
rev = predicted(ELL, reverse=True)
assert rev != stay
print(f'CONTROL (2) fires: parity reversed, {len(stay ^ rev)} cells differ')

# ---- figure, in (G, s)
G = lambda P: [(float(e) / 2, float(s)) for e, s in P]
def tint(c, f): c = colors.to_rgb(c); return tuple(1 - f * (1 - x) for x in c)
CZ, CW, CL = '#257de0', '#e07b25', '#3a9e4f'
fig, ax = plt.subplots(figsize=(5.6, 2.9))
ax.add_patch(Polygon(G([(Fr(1), Fr(0)), (Fr(2), Fr(1)), (Fr(1), Fr(1))]), closed=True, fc=tint(CZ, 0.12), ec='none'))
ax.add_patch(Polygon(G(L1), closed=True, fc=tint(CL, 0.55), ec=CL, lw=0.5))
for kind, w, P, l in sorted(drawn, key=lambda d: -len(d[1]) if d[0] != 'L' else 0):
    if kind == 'L':
        continue
    f = [0.85, 0.6, 0.42, 0.3, 0.22][min(len(w), 4)]
    c = CZ if kind == 'z' else CW
    ax.add_patch(Polygon(G(P), closed=True, fc=tint(c, f), ec=tint(c, 1.0), lw=0.25))
for x in (0.25, 0.5):
    ax.axvline(x, color='0.4', lw=0.4, ls=':')
ax.plot([0.5, 1], [0, 1], color='0.3', lw=0.5, ls='--')
cen = lambda P: (sum(x for x, _ in G(P)) / len(P), sum(y for _, y in G(P)) / len(P))
for kind, w, P, l in tree:
    if len(w) <= 1:
        x, y = cen(P)
        ax.text(x, y, f'${w}B$' if w else '$B$', fontsize=7, ha='center', va='center')
x, y = cen(L1)
ax.text(0.19, 0.5, '$L_1$', fontsize=8, ha='center', va='center')
ax.text(0.80, 0.13, r'$s = 2G - 1$', fontsize=6, rotation=0, color='0.3')
ax.text(0.09, 0.80, 'climbs', fontsize=6, ha='center', color='0.45', style='italic')
ax.text(0.88, 0.30, 'climbs', fontsize=6, ha='center', color='0.45', style='italic')
ax.text(0.75, 1.02, '$Z$', fontsize=8, ha='center', va='bottom')
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
ax.set_xticklabels(['0', '1/4', '1/2', '3/4', '1'])
ax.set_yticks([0, 0.5, 1])
ax.set_yticklabels(['0', '1/2', '1'])
ax.tick_params(labelsize=7)
ax.set_xlabel('$G$', fontsize=8, labelpad=1)
ax.set_ylabel('$s$', fontsize=8, labelpad=1)
ax.legend(handles=[Patch(fc=tint(CZ, 0.6), ec=CZ, lw=0.4, label=r'tree cells $W(B)$, $|W| \leq 4$ (Thm 1)'),
                   Patch(fc=tint(CW, 0.6), ec=CW, lw=0.4, label=r'window cells $J^{-1}(\cdot)$, $|W| \leq 3$ (Thm 2(i))'),
                   Patch(fc=tint(CL, 0.55), ec=CL, lw=0.4, label=r'ladder cell $L_1$ (Thm 2(ii))')],
          fontsize=5.8, loc='upper left', bbox_to_anchor=(0.0, -0.13), ncol=3, frameon=False, handlelength=1.2, columnspacing=1.0)
fig.tight_layout()
fig.savefig('figs/tree_panel.pdf', bbox_inches='tight')
fig.savefig('figs/tree_panel.png', dpi=220, bbox_inches='tight')
print('-> figs/tree_panel.pdf, figs/tree_panel.png')
