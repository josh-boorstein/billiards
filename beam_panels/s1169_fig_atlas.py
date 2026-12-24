"""[Deposit] TGT, Figure 3 (fig:atlas). Run by run_tgt.py. Paper: TGT = "Perpendicular beams in right triangles: above G = 1/4, every
staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on" (in
preparation).
Research name: probes/s1169_fig_atlas.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any), the output paths (figs/ under beam_panels/; no copy into the paper's source tree) and this paragraph.

s1169 -- tgt referee B B36(b) (user: add all four figures): the first-scale atlas in (e, s), Theorem B's object.
  e in (1/2, 2): above e = 1 the staying zone Z = {e - 1 < s < 1} with the tree cells W(B), |W| <= DEPTH_Z (tgt (L3));
  below, 1/2 < e < 1, the partner cells C_inf(p) = J^{-1}(p(B) | p(F) | p(F*)) of tgt Lemma lem:jaffine / (L4), |p| <= DEPTH_W,
  and the exit cell u = {2e - 1 < s < 1}; the involution J(e, s) = (2 - e, e - s) shown on one cell (C_inf(empty) -> F).
CELLS: B, F, F*, S, R, T, J exactly as probes/s1162_tgIV_panel_fig.py (T_G IV Fig. panel, deposited), exact Fractions; only the
  frame (e instead of G, e > 1/2), the labels and the J arrow are new.
PRE-REGISTERED CONTROL (asserted; written before the first run):
  (1) COMPLETENESS at small closing hit, as in s1162 but on 1/2 < e < 2: the staying closed cells of engine/tg_atlas.atlas with
      ell <= ELL are EXACTLY the predicted cells (tree, partner, exit cell u = L_1 cut at e = 1/2) with ell <= ELL.
  (2) FIRING: the partner parity rule reversed must make (1) fail.
  (3) J carries C_inf(empty) onto F (vertex sets equal).
PRIOR ART: tgt figures fig:stair, fig:regions, fig:chain (s1168) draw no atlas; T_G IV Fig. panel (s1162) is the same atlas in (G, s)
  on 0 < G < 1 -- reused here, not re-derived.
DATA: tg_atlas recomputed in-process; no store field.
Run: .venv/bin/python3.13 probes/s1169_fig_atlas.py -> tex/tgt/fig_atlas.pdf, data/scratch/s1169/fig_atlas.png
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import itertools
import os
import resource
import sys
from fractions import Fraction as Fr

resource.setrlimit(resource.RLIMIT_AS, (3 * 2**30, 3 * 2**30))
import _setup  # noqa: F401,E402  (deposit: replaces the research sys.path line)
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
def Jm(v): e, s = v; return (2 - e, e - s)
def Jinv(v): e, s = v; return (2 - e, 2 - e - s)


PM = {'S': Sm, 'R': Rm, 'T': Tm}
NU = {'S': lambda t, p: (t, p + t - 1), 'R': lambda t, p: (t + 2 * p, p), 'T': lambda t, p: (t + 2 * p, t + p)}
B = [(Fr(1), Fr(0)), (Fr(4, 3), Fr(1, 3)), (Fr(3, 2), Fr(1)), (Fr(4, 3), Fr(1))]
F = [(Fr(1), Fr(0)), (Fr(5, 4), Fr(1, 4)), (Fr(4, 3), Fr(2, 3)), (Fr(5, 4), Fr(3, 4))]
FS = [(Fr(4, 3), Fr(2, 3)), (Fr(7, 5), Fr(3, 5)), (Fr(3, 2), Fr(1)), (Fr(7, 5), Fr(1))]
U = [(Fr(1, 2), Fr(0)), (Fr(1), Fr(1)), (Fr(1, 2), Fr(1))]            # exit cell u: 2e - 1 < s < 1, 1/2 < e < 1


def apply(w, P):
    for L in reversed(w):
        P = [PM[L](v) for v in P]
    return P


def ellB(w):
    tp = (2, 1)
    for L in reversed(w):
        tp = NU[L](*tp)
    return 2 * (tp[0] + tp[1] - 1)


def partner(w, reverse=False):
    """C_inf(w) as a polygon, or None if w is not in the classes of (L4)."""
    if 'S' in w:
        return [Jinv(v) for v in apply(w, B)] if w[:w.index('S')].count('T') % 2 == 1 else None
    even = w.count('T') % 2 == 0
    X = (F if even else FS) if not reverse else (FS if even else F)
    return [Jinv(v) for v in apply(w, X)]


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


# ---- CONTROLS (1)-(2): completeness on 1/2 < e < 2 at ell <= ELL
ELL = 20


def predicted(ell_max, reverse=False):
    out, stack = [(U, 2)], ['']
    while stack:
        w = stack.pop()
        lz = ellB(w)
        if lz > ell_max:
            continue
        out.append((apply(w, B), lz))
        P = partner(w, reverse)
        if P is not None:
            out.append((P, lz + 2))
        stack += [L + w for L in 'SRT']
    return {(reduce(P), l) for P, l in out if l <= ell_max}


atl = tg_atlas.atlas(Fr(1, 2), Fr(2), Lmax=ELL + 2, amin=Fr(1, 10**12))
stay = {(reduce(c['poly']), c['ell']) for c in atl
        if c['kind'] == 'closed' and c['ell'] <= ELL and all(abs(k1) <= 1 for k1, _ in c['word'])}
mine = predicted(ELL)
assert stay == mine, (len(stay), len(mine), len(stay - mine), len(mine - stay))
print(f'CONTROL (1): {len(stay)} staying atlas cells on 1/2 < e < 2 with ell <= {ELL} = predicted (u included)')
rev = predicted(ELL, reverse=True)
assert rev != stay
print(f'CONTROL (2) fires: parity reversed, {len(stay ^ rev)} cells differ')
assert set(Jm(v) for v in partner('')) == set(F)
print('CONTROL (3): J(C_inf(empty)) = F')

# ---- figure, in (e, s)
DEPTH_Z, DEPTH_W = 4, 3
tree = [(''.join(t), apply(''.join(t), B)) for n in range(DEPTH_Z + 1) for t in itertools.product('SRT', repeat=n)]
win = [(w, partner(w)) for n in range(DEPTH_W + 1) for t in itertools.product('SRT', repeat=n)
       for w in [''.join(t)] if partner(w) is not None]
fl = lambda P: [(float(e), float(s)) for e, s in P]
cen = lambda P: (sum(x for x, _ in fl(P)) / len(P), sum(y for _, y in fl(P)) / len(P))
def tint(c, f): c = colors.to_rgb(c); return tuple(1 - f * (1 - x) for x in c)
CZ, CW, CU = '#257de0', '#e07b25', '#3a9e4f'
fig, ax = plt.subplots(figsize=(5.6, 2.6))
ax.add_patch(Polygon(fl([(Fr(1), Fr(0)), (Fr(2), Fr(1)), (Fr(1), Fr(1))]), closed=True, fc=tint(CZ, 0.12), ec='none'))
ax.add_patch(Polygon(fl(U), closed=True, fc=tint(CU, 0.55), ec=CU, lw=0.5))
for kind, cells in (('z', tree), ('w', win)):
    for w, P in sorted(cells, key=lambda d: -len(d[0])):
        f = [0.85, 0.6, 0.42, 0.3, 0.22][min(len(w), 4)]
        c = CZ if kind == 'z' else CW
        ax.add_patch(Polygon(fl(P), closed=True, fc=tint(c, f), ec=c, lw=0.25))
ax.axvline(1, color='0.4', lw=0.4, ls=':')
for w, P in tree:
    if len(w) <= 1:
        x, y = cen(P)
        ax.text(x, y, f'${w}(B)$' if w else '$B$', fontsize=6.5, ha='center', va='center')
x, y = cen(partner(''))
ax.text(x, y, r'$C_\infty(\emptyset)$', fontsize=5.5, ha='center', va='center')
xf, yf = cen(F)
ax.annotate('', xy=(xf, yf - 0.02), xytext=(x + 0.04, y - 0.06),
            arrowprops=dict(arrowstyle='->', lw=0.6, color='0.25', connectionstyle='arc3,rad=0.35'))
ax.add_patch(Polygon(fl(F), closed=True, fc='none', ec='0.15', lw=0.6, ls='--'))
ax.text(xf + 0.035, yf - 0.06, '$F$', fontsize=6.5, ha='center', va='center')
ax.text(0.93, 0.155, '$J$', fontsize=7, ha='center', color='0.25')
ax.text(0.62, 0.86, '$u$', fontsize=8, ha='center', va='center')
ax.text(1.72, 0.25, 'climbs', fontsize=6, ha='center', color='0.45', style='italic')
ax.text(1.5, 1.02, '$Z$', fontsize=8, ha='center', va='bottom')
ax.set_xlim(0.5, 2)
ax.set_ylim(0, 1)
ax.set_xticks([0.5, 1, 1.5, 2])
ax.set_xticklabels(['1/2', '1', '3/2', '2'])
ax.set_yticks([0, 0.5, 1])
ax.set_yticklabels(['0', '1/2', '1'])
ax.tick_params(labelsize=7)
ax.set_xlabel('$e = 2G$', fontsize=8, labelpad=1)
ax.set_ylabel('$s$', fontsize=8, labelpad=1)
ax.legend(handles=[Patch(fc=tint(CZ, 0.6), ec=CZ, lw=0.4, label=r'tree cells $W(B)$, $|W| \leq 4$'),
                   Patch(fc=tint(CW, 0.6), ec=CW, lw=0.4, label=r'partner cells $C_\infty(p)$, $|p| \leq 3$'),
                   Patch(fc=tint(CU, 0.55), ec=CU, lw=0.4, label=r'exit cell $u$')],
          fontsize=5.8, loc='upper left', bbox_to_anchor=(0.0, -0.15), ncol=3, frameon=False, handlelength=1.2, columnspacing=1.0)
fig.tight_layout()
fig.savefig('figs/fig_atlas.pdf', bbox_inches='tight')
fig.savefig('figs/fig_atlas.png', dpi=220, bbox_inches='tight')
print('-> figs/fig_atlas.pdf, figs/fig_atlas.png')
