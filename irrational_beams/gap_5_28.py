"""[Deposit] Remark 7.1 (the gap at 5/28) and Figure 3(b): the first-order mismatch of the two gluings (6705/5488 alpha^2, least at (e -
e*)/alpha^2 = -29325/76832), the exact gap for m <= 40, the non-closing limit itinerary. Paper: "Non-degenerate finite points of a
limit map lift to irrational right triangles with finitely many perpendicular beams" (in preparation). Research name:
probes/s1104_gap_5_28.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under irrational_beams/) and this
paragraph. Run through run_all.py.

s1104 — THE OWN-SHAPE GAP AT THE DEGENERATE FINITE POINT G* = 5/28 (queue s1103-a, beamcorr referee B13; FA′ problem 5): its exact size,
what fills it at finite m, and why the fill is not bounded in the limit. Post hoc (not pre-registered): an exploratory first look that the
user asked for (s1104: *merge the rows and run the probe*); the rows below are what the scratch look found, re-computed in one keeper.

OBJECTS. Shape at 5/28 (data/s979_limit_census_Q60.json): fans top→bottom with 18, 14, 2 hits; at α = 0 their cells are (6/7, 1),
(5/7, 6/7), (0, 5/7) (s979_lift.limit_fan ⊕ interval at e* = 2G* = 5/14). Gap(α) := the measure of (0, 1) not covered by the three fans'
realised intervals at angle α (s979_fancalc.fan, exact in mpmath); g(m) := min over α ∈ (π/(2m+1), π/(2m)).

ROWS.
 (A) g(m), m = 8 … 40 (selected), against the first-order prediction (6705/5488)·α², i.e. m²g → 6705π²/21952 ≈ 3.01456 (the minimum over
     e₂ of the junction mismatch in s979_limit_census.degenerate_lift's own first-order end data; minimiser e₂ = −29325/76832, which also
     predicts G_min = 5/28 + (e₂/2)(π/2m)²). CONTROL that fires: the lifting degenerate point 3/40 gives g = 0 (≤ 1e-18).
 (B) the fill of the gap at the minimising angle, m = 8, 10, 12 (float tracer s979_ftrace, cap 3000): finite fans by hit count ⊕ capped
     measure; and the dominant fill word's first 13 steps.
 (C) the limit orbit that a fill sharing the 14-hit fan's top graze must follow: from s₀ = 6/7, the 14-hit word's first 12 steps, then the
     other sign at hit 13 (the dir13 graze: p = 0) — exact limit calculus ([TG-CONJ]'s, δ unrestricted so over-steps are allowed),
     followed to N hits: does it close, does it branch, how does (k₁, k₂) move.
 (C′) (s1104, same session, user: *go ahead*) the case split in e₂ := (e − e*)/α²: the binding constraint at each open own-fan end, from the
     first-order end data — the 14-hit fan's top is dir13 for e₂ < −5655/19208 (else t8), the 18-hit fan's bottom t18 for e₂ > −29325/76832
     (else t8), the 14-hit fan's bottom t6 for e₂ > −5655/19208 (else dir2 = the 2-hit fan's top, shared); and (C)'s orbit is EXACTLY
     4-periodic modulo (k₁, k₂, p) ↦ (k₁, k₂ − 2, p − 2) from hit 13 with sgn p = −1 (the successor rule commutes with that translation:
     δ ↦ δ − 2, same fractional part, so no graze ever) ⇒ it never closes (k₁ ∈ {3, −4}). The other branches at the open ends (t18, t8 at
     6/7; t6, dir2 at 5/7) DO reach closing transitions, and their graze graphs have cycles (infinitely many closing words).
 (D) the shortest OTHER closing limit orbit from s₀ (state-deduplicated BFS, branching at every graze): a 64-hit palindrome; inserted
     between the 18- and 14-hit fans, the first-order tiling test (all junction mismatches ≥ 0, its own width ≥ 0): minimal residual.
Could have come out otherwise: (A) m²g → 0 (a closing own shape — it does for 3/40); (B) one bounded fan filling the gap at every m;
(C) a closing orbit (a candidate collapsing fan of bounded length, the WF(m, 4)-at-¼ mechanism, §s1048 (4)(b)); (D) residual 0.
PRIOR ART: rulings.py NCYL-752, NCYL-759, NCYL-753 (own-shape non-lift, multi-gluing, over-steps); general_triangles.md §s1048 (4)
([LIFT-CONV]: non-collapsing fans converge to T_G's cells, so "another shape" = own cells ⊕ collapsing fans); §s979 (5); §s980 (1)
(the limit calculus allows any δ); grep "5/28" in rulings → only those; no gap-width-vs-m or graze-branch measurement found.
DATA: data/s979_limit_census_Q60.json (the shape); data_index.py --grep gap → no column for it.
Usage: python probes/s1104_gap_5_28.py → data/s1104_gap_5_28.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
import math
import sys
from collections import deque
from fractions import Fraction as Fr

import sympy as sp
from mpmath import mp, mpf, pi

import fancalc as FC
import lift_check as L
import limit_census as C
from fan_trace import trace, steps

mp.dps = 40
SHAPES = {r['G']: r['shape'] for r in json.load(open('data/limit_census_Q60.json'))}


def expand_m(tok, m):
    return [sg * (m + d) for sg, d in L.expand(tok)]


def cover(al, Ds):
    iv = []
    for D in Ds:
        f = FC.fan(al, D)
        if f is None or f.get('empty'): return None
        iv.append((max(f['lo'], mpf(0)), min(f['hi'], mpf(1))))
    iv.sort()
    gaps, x = [], mpf(0)
    for lo, hi in iv:
        if lo > x: gaps.append((x, lo))
        x = max(x, hi)
    if x < 1: gaps.append((x, mpf(1)))
    return gaps


def gapw(al, Ds):
    g = cover(al, Ds)
    return None if g is None else sum(b - a for a, b in g)


def min_gap(Ds, m, N=400):
    lo, hi = pi / (2 * m + 1), pi / (2 * m)
    best = None
    for k in range(1, N):
        a = lo + (hi - lo) * k / N; v = gapw(a, Ds)
        if v is not None and (best is None or v < best[1]): best = (a, v)
    a, v = best; h = (hi - lo) / N
    for _ in range(60):
        v, a = min((t, c) for c in (a - h, a - h / 2, a, a + h / 2, a + h) for t in [gapw(c, Ds)] if t is not None); h /= 2
    return a, v


def first_order_ends(shape, estar):
    """s979_limit_census.degenerate_lift's per-fan first-order end data (lower roots at lo, upper at hi), with point intervals allowed."""
    src = open('limit_census.py').read()
    body = src[src.index('def degenerate_lift'):src.index('    # candidate e2 from all pairwise')]
    body = body.replace('def degenerate_lift(shape, estar):', 'def _ends(shape, estar):').replace(
        'ivs = L.interval(cons, Fr(estar))', 'ivs = _interval2(cons, Fr(estar))') + '    return ends\n'

    def _interval2(cons, e):
        lo, hi = Fr(-10), Fr(10)
        for g, lab in cons:
            a, b = g.s, g.e * e + g.c
            if a > 0: lo = max(lo, -b / a)
            elif a < 0: hi = min(hi, -b / a)
            elif b < 0: return None
        return (lo, hi) if lo <= hi else None
    ns = dict(C.__dict__); ns['_interval2'] = _interval2
    exec(body, ns)
    return ns['_ends'](shape, estar)


def first_order_min(ends, degenerate=()):
    """min over e₂ of the summed junction ⊕ end mismatches (units α²), subject to every mismatch ≥ 0 and each listed degenerate fan's width ≥ 0."""
    val = lambda r, v: r[1] + r[2] * v
    def terms(v):
        J = len(ends)
        t = [max(val(r, v) for r in ends[i][0]) - min(val(r, v) for r in ends[i + 1][1]) for i in range(J - 1)]
        t += [-min(val(r, v) for r in ends[0][1]), max(val(r, v) for r in ends[-1][0])]
        w = [min(val(r, v) for r in ends[i][1]) - max(val(r, v) for r in ends[i][0]) for i in degenerate]
        return t, w
    allr = [r for e_ in ends for b in e_ for r in b] + [('z', 0, 0)]
    cands = {sp.nsimplify((b[1] - a[1]) / (a[2] - b[2])) for a in allr for b in allr if a[2] != b[2]}
    best = None
    for v in cands:
        t, w = terms(v)
        if min(t) < 0 or (w and min(w) < 0): continue
        if best is None or sum(t) < best[0]: best = (sum(t), v, t)
    return best


def succ(e, k1, k2, p):
    """limit-calculus successors of state (k₁, k₂, p) at a point; two at a graze (p = 0: both signs; |t′| = 1: both roundings)."""
    out = []
    for sg in ([1 if p > 0 else -1] if p != 0 else [1, -1]):
        k1n = -k1 + sg; x = (-p + k1n * e - k2) / 2 * sg
        d0 = math.floor(x + Fr(1, 2)); ds = [d0]
        if abs(x - d0) == Fr(1, 2): ds.append(d0 + (1 if x - d0 > 0 else -1))
        for d in ds:
            k2n = -k2 - 2 * sg * d
            out.append(((sg, d), (k1n, k2n, -p + 2 * (k1n * e + k2n)), k1n == 0 and k2n == 0))
    return out


def tokf(sg, d): return ('-' if sg < 0 else '') + 'm' + ('' if d == 0 else '%+d' % d)


def main():
    out = {}
    G = '5/28'; e = 2 * Fr(G); shape = SHAPES[G]
    # (A)
    ends = first_order_ends(shape, str(e))
    g1, e2, _ = first_order_min(ends)
    pred = float(g1 * sp.pi ** 2 / 4)
    rowsA = []
    for m in (8, 10, 12, 16, 20, 25, 30, 40):
        a, v = min_gap([expand_m(t, m) for t in shape], m)
        rowsA.append(dict(m=m, G=float(pi / (2 * a) - m), gap=float(v), m2gap=float(v * m * m),
                          G_pred=float(Fr(5, 28) + float(e2) / 2 * (math.pi / (2 * m)) ** 2)))
        print('A', rowsA[-1], flush=True)
    ctrl = []
    for m in (12, 14):
        a, v = min_gap([expand_m(t, m) for t in SHAPES['3/40']], m); ctrl.append(dict(m=m, gap=float(v)))
    out['A'] = dict(first_order_gap=str(g1), e2=str(e2), m2gap_limit=str(sp.nsimplify(g1 * sp.pi ** 2 / 4)), m2gap_limit_float=pred,
                    rows=rowsA, control_3_40=ctrl)
    assert all(c['gap'] < 1e-15 for c in ctrl), ctrl
    assert abs(rowsA[-1]['m2gap'] - pred) < 0.01 and rowsA[-1]['m2gap'] > pred
    # (B)
    rowsB = []
    for m in (8, 10, 12):
        Ds = [expand_m(t, m) for t in shape]; a, v = min_gap(Ds, m)
        (lo, hi), = [g for g in cover(a, Ds) if g[1] - g[0] > 1e-12]
        al = float(a); memo = {}
        def it(s):
            if s not in memo:
                ks, why = trace(al, s, 3000); memo[s] = (steps(ks), why)
            return memo[s]
        def refine(s0, s1):
            if it(s0) == it(s1) or s1 - s0 < 1e-11: return
            mid = (s0 + s1) / 2; refine(s0, mid); refine(mid, s1)
        pts = [float(lo) + float(hi - lo) * i / 60 for i in range(61)]
        for i in range(60): refine(pts[i], pts[i + 1])
        ss = sorted(memo); fin, capm, pieces = {}, 0.0, []
        for s in ss:
            st, why = memo[s]
            if pieces and pieces[-1][2] == st and pieces[-1][3] == why: pieces[-1][1] = s
            else: pieces.append([s, s, st, why])
        for l, h, st, why in pieces:
            if why == 'headon': fin[len(st)] = fin.get(len(st), 0) + (h - l)
            else: capm += h - l
        dom = max((p for p in pieces if p[3] == 'headon'), key=lambda p: p[1] - p[0])
        rowsB.append(dict(m=m, gap=(float(lo), float(hi)), capped=capm, fill={k: w for k, w in sorted(fin.items()) if w > 1e-6},
                          dominant_hits=len(dom[2]), dominant_width=dom[1] - dom[0],
                          dominant_prefix13=' '.join(tokf(1 if d > 0 else -1, abs(d) - m) for d in dom[2][:13])))
        print('B', rowsB[-1], flush=True)
    out['B'] = rowsB
    # (C)
    s0 = Fr(6, 7); w14 = L.expand(shape[1]); st = (0, 0, s0)
    for t in w14[:12]: st = [x for x in succ(e, *st) if x[0] == t][0][1]
    alts = [x for x in succ(e, *st) if x[0] != w14[12]]
    assert len(alts) == 1 and st[2] == 0
    tok, st, _ = alts[0]; nbr = 0; marks = []; closed = None
    for n in range(14, 200001):
        nx = succ(e, *st)
        if len(nx) > 1: nbr += 1
        if any(c for _, _, c in nx): closed = n; break
        st = nx[0][1]
        if n in (100, 1000, 10000, 100000, 200000): marks.append(dict(n=n, k1=st[0], k2=st[1], p=float(st[2]), branch_points=nbr))
    out['C'] = dict(step13=tokf(*tok), closes_at=closed, marks=marks)
    # (C′) exact 4-periodicity modulo (0, -2, -2) from hit 13, checked on 4 periods, and the breakpoints
    s4 = alts[0][1]; seq = [s4]
    for _ in range(16): seq.append(succ(e, *seq[-1])[0][1])
    assert all(len(succ(e, *x)) == 1 and x[2] < 0 for x in seq)
    assert all(tuple(a - b for a, b in zip(seq[k + 4], seq[k])) == (0, -2, -2) for k in range(12))
    def root(fan, side, lab):
        return [r for r in ends[fan][side] if r[0] == lab][0][1:]
    bp = dict(top14_dir13_eq_t8=str(sp.solve(sp.Symbol('x') * (root(1, 1, 'dir13')[1] - root(1, 1, 't8<1')[1]) + root(1, 1, 'dir13')[0] - root(1, 1, 't8<1')[0])[0]),
              bot18_t18_eq_t8=str(sp.solve(sp.Symbol('x') * (root(0, 0, 't18>-1')[1] - root(0, 0, 't8>-1')[1]) + root(0, 0, 't18>-1')[0] - root(0, 0, 't8>-1')[0])[0]),
              bot14_t6_eq_dir2=str(sp.solve(sp.Symbol('x') * (root(1, 0, 't6>-1')[1] - root(1, 0, 'dir2')[1]) + root(1, 0, 't6>-1')[0] - root(1, 0, 'dir2')[0])[0]))
    out['Cprime'] = dict(period=4, translation=[0, -2, -2], from_hit=13, breakpoints=bp)
    print('Cprime', out['Cprime'], flush=True)
    assert bp['top14_dir13_eq_t8'] == '-5655/19208' and bp['bot14_t6_eq_dir2'] == '-5655/19208' and bp['bot18_t18_eq_t8'] == '-29325/76832'
    print('C', out['C'], flush=True)
    assert closed is None and nbr == 0
    # (D)
    start = (0, 0, s0); dist = {start: 0}; par = {start: None}; q = deque([start]); closes = []
    while q:
        x = q.popleft()
        if dist[x] >= 3000: continue
        for t, y, c in succ(e, *x):
            if c:
                w = [t]; z = x
                while par[z] is not None: z, tt = par[z]; w.append(tt)
                closes.append(w[::-1]); continue
            if y not in dist: dist[y] = dist[x] + 1; par[y] = (x, t); q.append(y)
    own = {tuple(L.expand(t)) for t in shape}
    other = sorted((w for w in closes if tuple(w) not in own), key=len)
    w64 = other[0]
    wt = ' '.join(tokf(*x) for x in w64)
    ends64 = first_order_ends(shape[:1] + [wt] + shape[1:], str(e))
    g64, e64, t64 = first_order_min(ends64, degenerate=(1,))
    out['D'] = dict(bfs_states=len(dist), closing_lengths_first_path=sorted({len(w) for w in closes}), shortest_other=len(w64),
                    palindrome=w64 == w64[::-1], word=wt, first_order_min=str(g64), e2=str(e64), terms=[float(z) for z in t64])
    print('D', {k: v for k, v in out['D'].items() if k != 'word'}, flush=True)
    assert len(w64) == 64 and g64 > 0
    json.dump(out, open('data/gap_5_28.json', 'w'), indent=1, default=str)
    print('wrote data/gap_5_28.json')


if __name__ == '__main__':
    main()
