"""[Deposit] Figure 4 (tree_window.pdf; fig_window.pdf in the paper): the window of Theorem 2.6(iv) -- the base cell cut by s = 2 - e and the
cells drawn, each asserted to be a staying atlas cell with its ell, with the control. Paper: "The limit map of perpendicular beams
in right triangles IV: the staying cells, generated and counted by one Farey tree" (IV, in preparation). Research name:
probes/s1158_tgIV_window_fig.py, copied verbatim except the path line (import _setup), the output paths (figs/ under
tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_tree.py.

s1158 — T_G IV referee R10 (user, option 1): Figure 2, the window of Theorem 2.6(iv) (Theorem 2 of the introduction).
  (a) the base cell B in (e, s), cut by the window line s = 2 - e and the exit line s = 5e - 6 into F, F* and the rest.
  (b) on 1/2 < e < 1 (1/4 < G < 1/2): the staying cells J^{-1}(X) of Theorem 2.6(iv), J(e, s) = (2 - e, e - s), for
      (a) X = USV(B), U in {R, T}* with #T odd; (b) X = W(F), W in {R, T}* with #T even; (c) X = W(F*), #T odd —
      all words up to length DEPTH, coloured by case, plus the chain J^{-1}(TR^k(F*)) accumulating at e = 1/2 (G = 1/4).
CELLS: B, F, F* and the panel maps S, R, T = C∘S exactly as T_G IV §2 (formulas of probes/s1069_tg2_tree_fig.py), exact
  Fractions; a projective map carries the vertices of a convex polygon to the vertices of its image.
CONTROL (asserted, independent of the theorem): every drawn cell is a CLOSED cell of the exact dynamics atlas
  engine/tg_atlas.atlas on 1/2 < e < 1 (same polygon after dropping collinear vertices), its orbit uses only levels |k1| <= 1
  (it stays), and its closing hit is ell(W(B)) + 2 with ell(W(B)) from Theorem 2.6(iii). Firing control: the same check with
  the parity rule reversed (W(F) for #T odd) must FAIL on every such cell.
PRIOR ART: T_G IV has one figure (fig:tree, probes/s1069_tg2_tree_fig.py, above 1/2 only); [TGV] Table 1 lists the window
  region but draws no tree pieces (grep 'F^\\*' tex/tg2 -> text only). No figure of the window exists.
DATA: tg_atlas recomputed in-process (about 1 s); no store field.
Run: .venv/bin/python3.13 probes/s1158_tgIV_window_fig.py -> tex/tgtree/fig_window.pdf, data/scratch/s1158/fig_window.png
"""
import sys, itertools, resource
resource.setrlimit(resource.RLIMIT_AS, (3 * 2**30, 3 * 2**30))
from fractions import Fraction as Fr
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import tg_atlas

def Rm(v): e, s = v; return ((3 * e - 2) / (2 * e - 1), (2 * e + s - 2) / (2 * e - 1))
def Sm(v): e, s = v; return ((4 - e) / (3 - e), (s - e + 2) / (3 - e))
def Cm(v): e, s = v; return ((5 * e - 6) / (4 * e - 5), (e - s) / (4 * e - 5))
def Tm(v): return Cm(Sm(v))
PM = {'S': Sm, 'R': Rm, 'T': Tm}
NU = {'S': lambda t, p: (t, p + t - 1), 'R': lambda t, p: (t + 2 * p, p), 'T': lambda t, p: (t + 2 * p, t + p)}
B = [(Fr(1), Fr(0)), (Fr(4, 3), Fr(1, 3)), (Fr(3, 2), Fr(1)), (Fr(4, 3), Fr(1))]
F = [(Fr(1), Fr(0)), (Fr(5, 4), Fr(1, 4)), (Fr(4, 3), Fr(2, 3)), (Fr(5, 4), Fr(3, 4))]
FS = [(Fr(4, 3), Fr(2, 3)), (Fr(7, 5), Fr(3, 5)), (Fr(3, 2), Fr(1)), (Fr(7, 5), Fr(1))]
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
def nT(w): return w.count('T')

# the pieces F, F* of B: check the theorem's two descriptions agree (vertices on the lines, inside B)
for P, sgn in ((F, 1), (FS, -1)):
    for e, s in P:
        assert sgn * (s - (5 * e - 6)) >= 0 and sgn * ((2 - e) - s) >= 0

DEPTH, CHAIN = 3, 6
drawn = []                                            # (case, word, polygon in (e, s) below 1/2, ell)
for n in range(DEPTH + 1):
    for t in itertools.product('SRT', repeat=n):
        w = ''.join(t)
        if 'S' in w:                                  # case (a): w = U S V, U in {R,T}*, #T(U) odd
            U = w[:w.index('S')]
            if nT(U) % 2 == 1:
                drawn.append(('a', w, [Jinv(v) for v in apply(w, B)], ellB(w) + 2))
        elif nT(w) % 2 == 0:
            drawn.append(('b', w, [Jinv(v) for v in apply(w, F)], ellB(w) + 2))
        else:
            drawn.append(('c', w, [Jinv(v) for v in apply(w, FS)], ellB(w) + 2))
for k in range(DEPTH, CHAIN + 1):
    w = 'T' + 'R' * k
    if not any(d[1] == w for d in drawn):
        drawn.append(('c', w, [Jinv(v) for v in apply(w, FS)], ellB(w) + 2))

# ---- CONTROL: against the exact atlas
def reduce(P):
    P = list(P); changed = True
    while changed and len(P) > 3:
        changed = False
        for i in range(len(P)):
            a, b, c = P[i - 1], P[i], P[(i + 1) % len(P)]
            if (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) == 0:
                P.pop(i); changed = True; break
    return frozenset(P)
LMAX = max(d[3] for d in drawn) + 2
atl = tg_atlas.atlas(Fr(1, 2), Fr(1), Lmax=LMAX, amin=Fr(1, 10**12))
closed = {reduce(c['poly']): c for c in atl if c['kind'] == 'closed'}
for case, w, P, l in drawn:
    c = closed.get(reduce(P))
    assert c is not None, (case, w, 'not an atlas cell')
    assert c['ell'] == l, (case, w, c['ell'], l)
    assert all(abs(k1) <= 1 for k1, k2 in c['word']), (case, w, 'climbs')
print(f'CONTROL atlas (Lmax {LMAX}): {len(drawn)}/{len(drawn)} drawn cells are staying atlas cells with ell = ell(W(B)) + 2')
fired = 0; tested = 0
for n in range(DEPTH + 1):
    for t in itertools.product('RT', repeat=n):
        w = ''.join(t); X = F if nT(w) % 2 == 1 else FS          # parity reversed
        tested += 1
        c = closed.get(reduce([Jinv(v) for v in apply(w, X)]))
        if c is None or c['ell'] != ellB(w) + 2 or any(abs(k1) > 1 for k1, _ in c['word']):
            fired += 1
assert fired == tested, (fired, tested)
print(f'CONTROL fires: parity reversed, {fired}/{tested} words fail')

# ---- figure
from matplotlib import colors
COL = {'a': '#257de0', 'b': '#e07b25', 'c': '#3a9e4f'}
def tint(c, f): c = colors.to_rgb(c); return tuple(1 - f * (1 - x) for x in c)
FL = lambda P: [(float(x), float(y)) for x, y in P]
fig, (axa, axb) = plt.subplots(1, 2, figsize=(5.0, 2.6), gridspec_kw={'width_ratios': [1, 2]})
# (a)
axa.add_patch(Polygon(FL(B), closed=True, fc='#eeeeee', ec='k', lw=0.6))
axa.add_patch(Polygon(FL(F), closed=True, fc=tint(COL['b'], 0.55), ec='k', lw=0.5))
axa.add_patch(Polygon(FL(FS), closed=True, fc=tint(COL['c'], 0.55), ec='k', lw=0.5))
axa.plot([1, 1.5], [1, 0.5], color='k', lw=0.6, ls='--', zorder=5); axa.plot([1.2, 1.4], [0, 1.0], color='k', lw=0.6, ls=':', zorder=5)
axa.text(1.21, 0.42, r'$F$', fontsize=8, ha='center'); axa.text(1.43, 0.83, r'$F^*$', fontsize=8, ha='center')
axa.text(1.30, 0.86, r'$B$', fontsize=7, ha='center', color='0.35')
axa.text(1.02, 0.93, r'$s=2-e$', fontsize=6); axa.text(1.33, 0.08, r'$s=5e-6$', fontsize=6)
axa.set_xlim(1, 1.5); axa.set_ylim(0, 1)
axa.set_xticks([1, 1.25, 4/3, 1.5]); axa.set_xticklabels(['1', '5/4', '4/3', '3/2'])
axa.set_yticks([0, 0.5, 1]); axa.set_yticklabels(['0', '1/2', '1'])
axa.tick_params(labelsize=6.5); axa.set_xlabel(r'$e$', fontsize=8, labelpad=1); axa.set_ylabel(r'$s$', fontsize=8, labelpad=1)
axa.set_title('(a)', fontsize=8)
# (b)
for case, w, P, l in sorted(drawn, key=lambda d: -len(d[1])):
    f = 0.9 if len(w) <= 1 else 0.6 if len(w) == 2 else 0.35
    axb.add_patch(Polygon(FL(P), closed=True, fc=tint(COL[case], f), ec=tint(COL[case], 1.0), lw=0.3))
LAB = {'': None, 'R': None, 'RR': None}       # labelled in the cell; the cells near e = 1/2 are labelled in the inset (s1161, referee B16)
for case, w, P, l in drawn:
    if w in LAB and (case, w) != ('a', ''):
        cx = sum(float(x) for x, _ in P) / len(P); cy = sum(float(y) for _, y in P) / len(P)
        name = {'a': f'${w}B$', 'b': f'${w}F$' if w else '$F$', 'c': f'${w}F^*$'}[case]
        if LAB[w] is None:
            axb.text(cx, cy, name, fontsize=6, ha='center', va='center')
        else:
            axb.annotate(name, (cx, cy), xytext=LAB[w], fontsize=6, ha='center',
                         arrowprops=dict(arrowstyle='-', lw=0.4, color='0.3'))
axb.axvline(0.5, color='k', lw=0.4, ls=':')
axb.set_xlim(0.5, 1); axb.set_ylim(0, 1)
axb.set_xticks([0.5, 2/3, 0.75, 1]); axb.set_xticklabels(['1/2', '2/3', '3/4', '1'])
axb.set_yticks([0, 0.5, 1]); axb.set_yticklabels(['0', '1/2', '1'])
axb.tick_params(labelsize=6.5); axb.set_xlabel(r'$e = 2G$', fontsize=8, labelpad=1)
from matplotlib.patches import Patch
axb.legend(handles=[Patch(fc=tint(COL[k], 0.6), ec=COL[k], lw=0.4, label=t) for k, t in
                    (('a', '(a) $J^{-1}(USV(B))$'), ('b', '(b) $J^{-1}(W(F))$'), ('c', '(c) $J^{-1}(W(F^*))$'))],
           fontsize=5.5, loc='upper left', bbox_to_anchor=(0.47, 1.0), frameon=False)
# inset: the cells near e = 1/2 magnified (s1161, referee B16)
ins = axb.inset_axes([0.03, 0.40, 0.40, 0.57])
for case, w, P, l in sorted(drawn, key=lambda d: -len(d[1])):
    f = 0.9 if len(w) <= 1 else 0.6 if len(w) == 2 else 0.35
    ins.add_patch(Polygon(FL(P), closed=True, fc=tint(COL[case], f), ec=tint(COL[case], 1.0), lw=0.3))
for case, w, P, l in drawn:
    POS = {('c', 'TR'): (0.533, 0.265), ('a', 'TRS'): (0.556, 0.265), ('c', 'T'): (0.578, 0.265), ('a', 'TS'): (0.601, 0.265)}
    if (case, w) in POS:
        cx = sum(float(x) for x, _ in P) / len(P); cy = sum(float(y) for _, y in P) / len(P)
        name = {'a': f'${w}B$', 'c': f'${w}F^*$'}[case]
        ins.annotate(name, (cx, cy), xytext=POS[(case, w)], fontsize=5, ha='center',
                     arrowprops=dict(arrowstyle='-', lw=0.3, color='0.3'))
ins.set_xlim(0.5, 0.612); ins.set_ylim(0, 0.3)
ins.set_xticks([0.5, 0.55, 0.6]); ins.set_xticklabels(['1/2', '0.55', '0.6']); ins.set_yticks([0, 0.25]); ins.set_yticklabels(['0', '1/4'])
ins.tick_params(labelsize=5, length=2, pad=1)
axb.indicate_inset_zoom(ins, edgecolor='0.6', lw=0.3)
axb.set_title('(b)', fontsize=8)
fig.tight_layout(w_pad=0.6)
fig.savefig('figs/tree_window.pdf', bbox_inches='tight')
fig.savefig('figs/tree_window.png', dpi=220, bbox_inches='tight')
print('-> figs/tree_window.pdf, figs/tree_window.png')
