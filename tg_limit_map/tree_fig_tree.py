"""[Deposit] Figure 3 (tree_tree.pdf; fig_tree.pdf in the paper): the tree of Theorem 1 -- the decomposition Z = B + R(Z) + T(Z) + S(Z), the
cells W(B) to depth 3 with their Farey edges; controls: each drawn cell's X-range is 1 + W((0, 1)), every drawn cell with ell <=
60 and X <= 6 is an atlas cell with Theorem 1(iii)'s ell, the four areas. Paper: "The limit map of perpendicular beams in right
triangles IV: the staying cells, generated and counted by one Farey tree" (IV, in preparation). Research name:
probes/s1069_tg2_tree_fig.py, copied verbatim except the path line (import _setup), the output paths (figs/ under tg_limit_map/),
the atlas (built here by the call that built the research cache, probes/s1029_gt_half_xy.py: tg_atlas.atlas(Fr(1), 2 - 1 / 6,
Lmax=60), instead of loading the cached pickle) and this paragraph. Run through run_tree.py.

s1069 — queue s1065-d item (4): T_G II figure `fig:tree` (Figure 3, §2), the tree of Theorem 1 drawn from its generators (second referee
B14 (a), s1068: "a figure of B and two generations of the tree in (G, s), each cell labelled by its word and Farey edge").
  (a) the panel (drawn in (G, s), labelled in (e, s) since s1158, T_G IV referee R5): the staying zone Z = B ⊔ R(Z) ⊔ T(Z) ⊔ S(Z) of Lemma tree:decomp (ii), the four pieces at their exact vertices.
  (b) the strip (X, v), 1 < X < 3 (S is the translation X -> X + 1, so the rest repeats), X = 1/(2(1 - G)), v = 1 - X(1 - s): the cells W(B), |W| <= 2, each labelled by W and its Farey edge
      W((0, 1)) (Theorem 1(ii); the X-range of the cell is 1 + the edge); |W| = 3 outlined. (e, s) -> (X, v) is projective, so
      cells stay polygons and the images of B's four vertices are the cell's vertices.
  (c) [s1162, T_G IV referee B15(b), user: the reduced version -- the fibre/panel bridge, not the collapse, which [AK26] Figs 1-2 draw]
      two fibres, X0 = 13/10 (theta = 3/10) and X1 = 7/4 (theta' = theta/(1 - 2 theta) = 3/4), marked in (b): on X0 the section of B
      is the rung v < 2 theta and the sections of the cells R W(B) tile the remainder; v -> (v - 2 theta)/(1 - 2 theta) carries them
      onto the sections of W(B) on X1 (rule (R2) read in the panel: the Idea paragraph of Theorem 2.6's proof).
      CONTROL (c), registered before the s1162 run: (i) exact -- B's section on X0 is (0, 3/5); for every word W with |W| <= 6 whose
      cell meets X1, the section of R W(B) on X0 is the image of W(B)'s section on X1 under the inverse rescaling, and the R W(B)
      sections tile [3/5, 1) up to the cells not drawn; (ii) the sections on X0 and X1 of the atlas's closed cells with ell <= 60 are
      exactly the drawn sections there with ell <= 60; (iii) FIRING: with theta' := theta/(1 - theta) (wrong) (i) fails.
      POST-RUN (disclosed): (ii) first failed 4 vs 3 on X0 -- the extra atlas cell lies below Z (v < 0) and climbs (k1 = -2); (ii)
      now compares the STAYING closed cells (|k1| <= 1 along the orbit), as Theorem 2.6 does.
CELLS: B and the panel maps S, R, T = C∘S exactly as T_G II §2 (same formulas as probes/s1029_tg_generated.py), exact Fractions.
CONTROL (asserted): every drawn W(B) with ell <= 60 and X <= 6 is a closed cell of the dynamics atlas with the same closing hit
  (data/scratch/s1029/atlas_half_L60_X6.pkl, engine/tg_atlas.py) — ell from Theorem 1(iii); and each cell's X-range equals 1 +
  W((0, 1)) computed from the matrices (tree:mats); and the four pieces of (a) have areas 1/12, 1/12, 1/48, 1/16 (sum 1/4).
PRIOR ART: probes/s1029_tg_generated.py (research picture of the whole staying zone, unlabelled); T_G II Figure 1
  (probes/s1065_fig1_panel.py: colours by level, not tree structure). No labelled tree figure exists (grep 'fig:tree' tex/ → none).
DATA: the s1029 atlas cache (scratch) for the control; no store field.
Run: .venv/bin/python3.13 probes/s1069_tg2_tree_fig.py -> tex/tgtree/fig_tree.pdf, data/scratch/s1069/fig_tree.png
"""
import sys, pickle, itertools
from fractions import Fraction as Fr
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

def Rm(v): e, s = v; return ((3 * e - 2) / (2 * e - 1), (2 * e + s - 2) / (2 * e - 1))
def Sm(v): e, s = v; return ((4 - e) / (3 - e), (s - e + 2) / (3 - e))
def Cm(v): e, s = v; return ((5 * e - 6) / (4 * e - 5), (e - s) / (4 * e - 5))
def Tm(v): return Cm(Sm(v))
PM = {'S': Sm, 'R': Rm, 'T': Tm}
NU = {'S': lambda t, p: (t, p + t - 1), 'R': lambda t, p: (t + 2 * p, p), 'T': lambda t, p: (t + 2 * p, t + p)}
MAT = {'S': (1, 1, 0, 1), 'R': (1, 0, 2, 1), 'T': (1, 1, 2, 1)}       # on theta-hat = X - 1 (tree:mats)
B = [(Fr(1), Fr(0)), (Fr(4, 3), Fr(1, 3)), (Fr(3, 2), Fr(1)), (Fr(4, 3), Fr(1))]

def mob(w, x):
    for L in reversed(w):
        a, b, c, d = MAT[L]; x = (a * x + b) / (c * x + d)
    return x
def cell(w):
    P, tp = B, (2, 1)
    for L in reversed(w):
        P = [PM[L](v) for v in P]; tp = NU[L](*tp)
    return P, 2 * (tp[0] + tp[1] - 1)
def xv(p): e, s = p; X = 1 / (2 - e); return (X, 1 - (1 - s) * X)
def area(P): return abs(sum(P[i][0] * P[(i + 1) % len(P)][1] - P[(i + 1) % len(P)][0] * P[i][1] for i in range(len(P)))) / 2

DEPTH = 3
cells = {}
for n in range(DEPTH + 1):
    for w in itertools.product('SRT', repeat=n):
        w = ''.join(w); P, l = cell(w); cells[w] = (P, l)

# ---- CONTROL 1: Farey edge = X-range - 1
for w, (P, l) in cells.items():
    Xs = [xv(v)[0] for v in P]
    edge = sorted((mob(w, Fr(0)), mob(w, Fr(1))))
    assert (min(Xs) - 1, max(Xs) - 1) == tuple(edge), (w, edge)
# ---- CONTROL 2: against the dynamics atlas
import tg_atlas  # deposit: the research run loaded a cached pickle of this call (s1029_gt_half_xy.py, L = 60, XMAX = 6)
atl = tg_atlas.atlas(Fr(1), 2 - 1 / 6, Lmax=60)
dyn = {frozenset(c['poly']): c['ell'] for c in atl if c['kind'] == 'closed'}
nchk = 0
for w, (P, l) in cells.items():
    if l <= 60 and max(xv(v)[0] for v in P) <= 6:
        assert dyn.get(frozenset(P)) == l, (w, l, dyn.get(frozenset(P)))
        nchk += 1
print(f'CONTROL atlas: {nchk}/{len(cells)} drawn cells checked (ell <= 60, X <= 6), all atlas cells with Theorem 1(iii) ell')
# ---- CONTROL 3: the decomposition of (a), in (G, s)
def gsP(P): return [(e / 2, s) for e, s in P]
Zg = [(Fr(1, 2), Fr(0)), (Fr(1), Fr(1)), (Fr(1, 2), Fr(1))]
Bg = [(Fr(1, 2), Fr(0)), (Fr(2, 3), Fr(1, 3)), (Fr(3, 4), Fr(1)), (Fr(2, 3), Fr(1))]
Rg = [(Fr(1, 2), Fr(0)), (Fr(2, 3), Fr(1)), (Fr(1, 2), Fr(1))]
Tg = [(Fr(2, 3), Fr(1, 3)), (Fr(3, 4), Fr(1, 2)), (Fr(3, 4), Fr(1))]
Sg = [(Fr(3, 4), Fr(1, 2)), (Fr(1), Fr(1)), (Fr(3, 4), Fr(1))]
assert sorted(gsP(B)) == sorted(Bg)
assert [area(P) for P in (Bg, Rg, Tg, Sg)] == [Fr(1, 12), Fr(1, 12), Fr(1, 48), Fr(1, 16)] and area(Zg) == Fr(1, 4)
assert sorted(gsP([Rm(v) for v in [(Fr(1), Fr(0)), (Fr(2), Fr(1)), (Fr(1), Fr(1))]])) == sorted(Rg)   # R(Z) = image of Z's vertices
print('CONTROL decomposition: areas 1/12 + 1/12 + 1/48 + 1/16 = 1/4; R(Z) = R(vertices of Z)')

# ---- (c) the fibre bridge (s1162)
TH = Fr(3, 10); X0 = 1 + TH; TH1 = TH / (1 - 2 * TH); X1 = 1 + TH1
def section(Q, X):
    """v-interval of the convex polygon Q (in (X, v)) on the vertical line X, or None"""
    pts = []
    for i in range(len(Q)):
        (xa, va), (xb, vb) = Q[i], Q[(i + 1) % len(Q)]
        if xa == xb:
            if xa == X: pts += [va, vb]
            continue
        if min(xa, xb) <= X <= max(xa, xb):
            pts.append(va + (vb - va) * (X - xa) / (xb - xa))
    if not pts: return None
    lo, hi = min(pts), max(pts)
    return (lo, hi) if hi > lo else None
DC = 6
fib = {}
for n in range(DC + 2):
    for w in itertools.product('SRT', repeat=n):
        w = ''.join(w)
        P, l = cells[w] if w in cells else cell(w)
        Q = [xv(v) for v in P]
        for nm, X in (('X0', X0), ('X1', X1)):
            sec = section(Q, X)
            if sec: fib.setdefault(nm, {})[w] = (sec, l)
assert fib['X0'][''][0] == (Fr(0), 2 * TH)
def bridge_ok(th1):
    ok = True
    for w, (sec, l) in fib['X1'].items():
        if len(w) > DC: continue
        img = tuple(2 * TH + (1 - 2 * TH) * v for v in sec) if th1 == TH1 else None
        got = fib['X0'].get('R' + w, (None,))[0]
        if th1 != TH1:            # wrong theta': compare against the sections on the wrong fibre
            Xw = 1 + th1
            secw = section([xv(v) for v in cell(w)[0]], Xw)
            img = tuple(2 * TH + (1 - 2 * TH) * v for v in secw) if secw else None
        ok &= (got == img)
    return ok
assert bridge_ok(TH1)
rem = sorted(sec for w, (sec, l) in fib['X0'].items() if w.startswith('R') and len(w) <= DC + 1)
assert rem[0][0] == 2 * TH and all(a[1] <= b[0] for a, b in zip(rem, rem[1:]))       # disjoint, inside the remainder
assert not bridge_ok(TH / (1 - TH))
for nm in ('X0', 'X1'):                                   # theta rational: the drawn sections tile [0, 1) exactly (finite partitions)
    segs = sorted(sec for sec, l in fib[nm].values())
    assert segs[0][0] == 0 and segs[-1][1] == 1 and all(a[1] == b[0] for a, b in zip(segs, segs[1:])), (nm, segs)
dynsec = {}
for c in atl:
    if c['kind'] == 'closed' and c['ell'] <= 60 and all(abs(k1) <= 1 for k1, _ in c['word']):
        Q = [xv(v) for v in c['poly']]
        for nm, X in (('X0', X0), ('X1', X1)):
            sec = section(Q, X)
            if sec: dynsec.setdefault(nm, set()).add((sec, c['ell']))
for nm in ('X0', 'X1'):
    mine = {(sec, l) for w, (sec, l) in fib[nm].items() if l <= 60}
    assert dynsec[nm] == mine, (nm, len(dynsec[nm]), len(mine))
print(f"CONTROL (c): rung (0, 3/5) on X0; R W(B) on X0 = rescaled W(B) on X1 for all {sum(len(w) <= DC for w in fib['X1'])} words; "
      f"atlas sections with ell <= 60 = drawn ({len(dynsec['X0'])} on X0, {len(dynsec['X1'])} on X1); wrong theta' fires")

# ---- figure
from matplotlib import colors
BLUE = '#257de0'                                       # Figure 1's 'other closed form' hue: these are those cells
def tint(f): c = colors.to_rgb(BLUE); return tuple(1 - f * (1 - x) for x in c)
FILL = {0: tint(1.0), 1: tint(0.62), 2: tint(0.32)}
EDGE = tuple(0.55 * x for x in colors.to_rgb(BLUE))
def fs(x): return f'{x.numerator}/{x.denominator}' if x.denominator > 1 else f'{x.numerator}'
def lab(w):
    a, b = sorted((mob(w, Fr(0)), mob(w, Fr(1))))
    return (f'${w}B$' if w else '$B$'), f'$({fs(a)},{fs(b)})$'

# s1164 (T_G IV referee C17, user option 1): (b) labels |W| <= 1 (and SRB, STB) only, the depth-2 cells near X = 1, 5/3 named in
# the caption; (c) widened by rebalancing the panels.
fig, (axa, axb, axc) = plt.subplots(1, 3, figsize=(6.0, 2.75), gridspec_kw={'width_ratios': [1, 2.0, 1.15]})
# (a)
F = lambda P: [(float(x), float(y)) for x, y in P]
REG = [(Rg, '#e9eef5', r'$R(Z)$', (0.56, 0.86)), (Tg, '#e9eef5', r'$T(Z)$', (0.715, 0.70)), (Sg, '#e9eef5', r'$S(Z)$', (0.83, 0.92))]
for P, c, t, xy in REG:
    axa.add_patch(Polygon(F(P), closed=True, fc=c, ec='k', lw=0.5))
    axa.text(*xy, t, fontsize=7, ha='center', va='center')
axa.add_patch(Polygon(F(Bg), closed=True, fc=FILL[0], ec='k', lw=0.6))
axa.text(0.635, 0.52, r'$B$', fontsize=8, ha='center', va='center', color='white')
axa.plot([0, 1], [-1, 1], color='k', lw=0.4)
axa.set_xlim(0.5, 1.0); axa.set_ylim(0, 1.0)
axa.set_xticks([0.5, 2/3, 0.75, 1]); axa.set_xticklabels(['1', '4/3', '3/2', '2'])   # s1158 (T_G IV referee R5): panel (a) labelled in (e, s), e = 2G; geometry unchanged
axa.set_yticks([0, 1/3, 0.5, 1]); axa.set_yticklabels(['0', '1/3', '1/2', '1'])
axa.tick_params(labelsize=6.5); axa.set_xlabel(r'$e = 2G$', fontsize=8, labelpad=1); axa.set_ylabel(r'$s$', fontsize=8, labelpad=1)
axa.text(0.85, 0.35, r'$s = e-1$', fontsize=6.5, rotation=0, ha='left')
axa.set_title('(a)', fontsize=8)
# (b)
XMAX = 3
for w, (P, l) in sorted(cells.items(), key=lambda kv: len(kv[0])):
    Q = F([xv(v) for v in P])
    if len(w) <= 2:
        axb.add_patch(Polygon(Q, closed=True, fc=FILL[len(w)], ec=EDGE, lw=0.45, zorder=2))
    else:
        axb.add_patch(Polygon(Q, closed=True, fill=False, ec=EDGE, lw=0.25, ls='-', zorder=3))
# labels: inside if the cell is wide at its centroid height, else on a leader above (R-side, v near 1) / below (T-side)
INSIDE = {'': (1.5, 0.5), 'S': (2.5, 0.5), 'R': (1.2, 0.83), 'T': (1.8, 0.17), 'SR': (2.2, 0.83),
          'ST': (2.8, 0.17)}
OUT = {'RR': (1.07, 1.12), 'RT': (1.25, 1.36), 'RS': (1.45, 1.12), 'TS': (1.55, -0.12), 'TT': (1.75, -0.36), 'TR': (1.93, -0.12)}
for w, (P, l) in cells.items():
    if len(w) > 2 or w == 'SS' or w in OUT: continue     # SS B lies at 3 < X < 4, beyond the strip drawn; OUT: caption (s1164)
    t1, t2 = lab(w)
    Q = [xv(v) for v in P]; cx = float(sum(q[0] for q in Q) / 4); cy = float(sum(q[1] for q in Q) / 4)
    col = 'white' if len(w) == 0 else 'k'
    if w in INSIDE:
        x, y = INSIDE[w]
        axb.text(x, y + 0.05, t1, fontsize=7, ha='center', va='bottom', color=col, zorder=5)
        axb.text(x, y - 0.03, t2, fontsize=6, ha='center', va='top', color=col, zorder=5)
    else:
        x, y = OUT[w]; up = y > 0.5
        axb.annotate('', xy=(cx, cy), xytext=(x, y + (-0.06 if up else 0.06)),
                     arrowprops=dict(arrowstyle='-', lw=0.35, color='0.3', shrinkA=0, shrinkB=0), zorder=4)
        axb.text(x, y, t1 + '\n' + t2, fontsize=6, ha='center', va='bottom' if up else 'top', zorder=5, linespacing=1.1)
for X in range(2, XMAX):
    axb.axvline(X, color='0.4', lw=0.4, ls=':', zorder=1)
axb.set_xlim(1, XMAX); axb.set_ylim(-0.3, 1.3)
axb.set_xticks([1, 4/3, 1.5, 5/3, 2, 2.5, 3]); axb.set_xticklabels(['1', '4/3', '3/2', '5/3', '2', '5/2', '3'])
axb.set_yticks([0, 1]); axb.tick_params(labelsize=6.5)
axb.spines['top'].set_visible(False); axb.spines['right'].set_visible(False)
axb.spines['left'].set_bounds(0, 1)
axb.plot([1, XMAX], [0, 0], color='k', lw=0.5, zorder=1); axb.plot([1, XMAX], [1, 1], color='k', lw=0.5, zorder=1)
axb.set_xlabel(r'$X = 1/(2(1-G))$', fontsize=8, labelpad=1); axb.set_ylabel(r'$v$', fontsize=8, labelpad=-4)
axb.set_title('(b)', fontsize=8)
# (c) the fibre bridge (s1162)
RED = '#c0392b'
for X in (X0, X1):
    axb.plot([float(X)] * 2, [0, 1], color=RED, lw=0.7, ls='--', zorder=6)
axb.text(float(X0), 1.03, r'$X_0$', color=RED, fontsize=6.5, ha='center', va='bottom', zorder=6)
axb.text(float(X1), 1.03, r'$X_1$', color=RED, fontsize=6.5, ha='center', va='bottom', zorder=6)
W0, W1, BW = 0.0, 1.0, 0.3
def depth_fill(w): return FILL[min(len(w), 2)] if len(w) <= 2 else tint(0.18)
for nm, x0, strip in (('X0', W0, fib['X0']), ('X1', W1, fib['X1'])):
    for w, (sec, l) in sorted(strip.items(), key=lambda kv: len(kv[0])):
        lo, hi = float(sec[0]), float(sec[1])
        axc.add_patch(Polygon([(x0, lo), (x0 + BW, lo), (x0 + BW, hi), (x0, hi)], closed=True, fc=depth_fill(w), ec=EDGE, lw=0.3))
    axc.add_patch(Polygon([(x0, 0), (x0 + BW, 0), (x0 + BW, 1), (x0, 1)], closed=True, fill=False, ec='k', lw=0.5))
LABC = {('X0', ''): ('$B$', 'white'), ('X0', 'R'): ('$RB$', 'k'), ('X0', 'RT'): ('$RTB$', 'k'),
        ('X1', ''): ('$B$', 'white'), ('X1', 'T'): ('$TB$', 'k')}
for (nm, w), (t, col) in LABC.items():
    sec = fib[nm][w][0]; x0 = W0 if nm == 'X0' else W1
    axc.text(x0 + BW / 2, float(sec[0] + sec[1]) / 2, t, fontsize=6, ha='center', va='center', color=col)
mid = fib['X0']['R'][0][0]                                # the RB / RTB boundary maps to the B / TB boundary
for v0, v1 in ((2 * TH, 0), (mid, fib['X1'][''][0][0]), (1, 1)):
    axc.plot([W0 + BW, W1], [float(v0), float(v1)], color=RED, lw=0.5, ls='--')
axc.annotate('', xy=(W0 - 0.04, 0), xytext=(W0 - 0.04, float(2 * TH)), arrowprops=dict(arrowstyle='<->', lw=0.4, color='0.2'))
axc.text(W0 - 0.07, float(TH), 'rung', fontsize=6, rotation=90, ha='right', va='center')
axc.text(W0 + BW / 2, -0.04, r'$X_0 = \frac{13}{10}$', fontsize=6, ha='center', va='top', color=RED)
axc.text(W1 + BW / 2, -0.04, r'$X_1 = \frac{7}{4}$', fontsize=6, ha='center', va='top', color=RED)
axc.text((W0 + BW + W1) / 2 - 0.02, 0.12, r'$\frac{v - 2\theta}{1 - 2\theta}$', fontsize=6.5, ha='center', va='center')
axc.set_xlim(-0.25, 1.35); axc.set_ylim(-0.3, 1.3)
axc.axis('off')
axc.set_title('(c)', fontsize=8)
fig.tight_layout(w_pad=1.0)
fig.savefig('figs/tree_tree.pdf', bbox_inches='tight')
fig.savefig('figs/tree_tree.png', dpi=220, bbox_inches='tight')
print('-> figs/tree_tree.pdf, figs/tree_tree.png')
