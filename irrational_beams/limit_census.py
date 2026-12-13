"""[Deposit] Section 7, the census of in-range finite points of T_G with denominator <= 60 (37 points; the hypotheses of Theorem 4.4 at each), and the exact limit splitting (split_fans) used by lift_shapes.py and limit_points_q60.py. Paper: "Non-degenerate finite points of a limit map lift to irrational right triangles with finitely many perpendicular beams" (in preparation). Research name: probes/s979_limit_census.py, copied verbatim except imports (deposit names), paths (data/ under irrational_beams/) and this paragraph. Run through run_all.py (python limit_census.py 60).

s979 — a CENSUS OF FINITE POINTS OF THE α → 0 LIMIT CALCULUS (the T_G picture of §s979 (4)) at rational e = 2G, by EXACT interval
splitting, and Theorem L's hypotheses at each point found (queue s973-d: *which G\\*, beyond q = 24?*; s979-a: which lift).
THE LIMIT DYNAMICS. State after a hit: (k₁, k₂) of ψ = k₀π + k₁ε + k₂α (k₀ even automatically) and the moment p(s) = a·s + b (exact). The next
step has sign sg = sgn p and the UNIQUE δ with |t′| < 1, where t′ = −p + k₁′e − k₂ − 2·sg·δ, k₁′ = −k₁ + sg (so δ is a rounding of an affine
function of s: an interval splits at the thresholds where t′ = ±1, i.e. at A-grazes; it also splits where p = 0, the O-grazes). A piece
closes (head-on) when k₁ = k₂ = 0. At e a finite point, the pieces closing within the cap tile (0, 1).
PRE-REGISTERED (s979, before this run): (C1) control — at q ≤ 24 it finds exactly §s973 (8)'s 12 finite points (G* = ¼, 3/8, 5/12, 7/16,
9/20, 11/24, 1/12, 1/16, 3/16, 1/24, 5/24, 7/24) and their fan shapes agree with §s979 (2)–(4); (C2) at 24 < q ≤ Q_max the finite points it
finds satisfy Theorem L's hypotheses except where a fan is empty in the limit (the WF(·, 4) mode). Could come out otherwise: (C1) a
missing or extra point (instrument or §s973 wrong), (C2) a degenerate point with a NEGATIVE second-order slack (no lift).
PRIOR ART: §s973 (8) (T_G finite points at q ≤ 24, from probes/s662_tg.py's T_G); [TG-COUNT] (at ¼ < G < ½ T_G's first-pair partition is
finite iff [CF-BOTTOM]'s cell exists — a statement about the FIRST PAIR, not the whole leg partition); §s979 (4) (Theorem L).
DATA: data/s979_lift.json (the 12 checked shapes).
Usage: python probes/s979_limit_census.py Qmax [cap] → data/s979_limit_census_Q<Qmax>.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
import math
import sys
from fractions import Fraction as Fr


def split_fans(e, cap=400, maxpieces=4000):
    """Partition (0, 1) at the limit, exact. Returns list of (lo, hi, steps) for closed pieces, and the open (capped) measure."""
    # piece: (lo, hi, a, b, k1, k2, steps)   p(s) = a s + b
    stack = [(Fr(0), Fr(1), Fr(1), Fr(0), 0, 0, ())]
    closed, opened = [], Fr(0)
    while stack:
        lo, hi, a, b, k1, k2, st = stack.pop()
        if len(st) >= cap or len(closed) + len(stack) > maxpieces:
            opened += hi - lo; continue
        # split at p = 0
        cuts = []
        if a != 0:
            z = -b / a
            if lo < z < hi: cuts.append(z)
        if cuts:
            z = cuts[0]
            stack.append((lo, z, a, b, k1, k2, st)); stack.append((z, hi, a, b, k1, k2, st)); continue
        mid = (lo + hi) / 2
        pm = a * mid + b
        if pm == 0: opened += hi - lo; continue
        sg = 1 if pm > 0 else -1
        k1n = -k1 + sg
        # t′(s) = −p(s) + k1n e − k2 − 2 sg δ ; choose δ with |t′| < 1 ⇒ δ = round((−p + k1n e − k2)/(2 sg))
        F = lambda s: -(a * s + b) + k1n * e - k2               # t′ + 2 sg δ
        # F is affine in s: split where F/(2sg) crosses a half-integer (t′ = ±1)
        F0, F1 = F(lo), F(hi)
        lo_v, hi_v = min(F0, F1), max(F0, F1)
        odd_cuts = []
        kmin = math.ceil((lo_v - 1) / 2); kmax = math.floor((hi_v - 1) / 2)
        for kk in range(kmin, kmax + 1):
            val = 2 * kk + 1                                       # F = odd integer ⇔ t′ = ±1
            if a != 0:
                s0 = (-(a * 0 + b) + k1n * e - k2 - val) / a      # solve −(a s + b) + k1n e − k2 = val
                if lo < s0 < hi: odd_cuts.append(s0)
        if odd_cuts:
            pts = sorted(set([lo] + odd_cuts + [hi]))
            for u, v in zip(pts, pts[1:]): stack.append((u, v, a, b, k1, k2, st))
            continue
        Fm = F(mid)
        delta = round(Fm / (2 * sg))
        tn = Fm - 2 * sg * delta
        if not (-1 < tn < 1): opened += hi - lo; continue
        k2n = -k2 - 2 * sg * delta
        an, bn = -a, -b + 2 * (k1n * e + k2n)
        stn = st + ((sg, delta),)
        if k1n == 0 and k2n == 0:
            closed.append((lo, hi, stn)); continue
        stack.append((lo, hi, an, bn, k1n, k2n, stn))
    return closed, opened


def merge(closed):
    """merge adjacent closed pieces with the same itinerary into fans (R-grazes are invisible in the limit)."""
    closed.sort()
    fans = []
    for lo, hi, st in closed:
        if fans and fans[-1][2] == st and fans[-1][1] == lo: fans[-1][1] = hi
        else: fans.append([lo, hi, st])
    return fans


def tok(st):
    return ' '.join(('-' if sg < 0 else '') + ('m' if d == 0 else 'm%+d' % d) for sg, d in st)


def main(Qmax, cap=400):
    import lift_check as L
    out = []
    seen = set()
    for q in range(2, Qmax + 1):
        for p in range(1, q):
            G = Fr(p, q)
            if G in seen or math.gcd(p, q) != 1: continue
            seen.add(G)
            closed, opened = split_fans(2 * G, cap=cap)
            if opened != 0: continue
            fans = merge(closed)
            if any(d > 0 for f in fans for sg, d in f[2]): continue           # a step beyond m: outside the chord lemma
            shape = [tok(f[2]) for f in sorted(fans, key=lambda f: -f[0])]     # top → bottom
            r = L.check(str(G), shape, 2 * G)
            row = dict(G=str(G), q=q, nfans=len(fans), shape=shape if sum(len(s.split()) for s in shape) < 400 else None,
                       hits=[len(f[2]) for f in sorted(fans, key=lambda f: -f[0])], lift_ok=r['ok'], pattern=r.get('pattern'),
                       shared=r.get('shared'), gprime=r.get('gprime'), degenerate=r.get('degenerate'))
            out.append(row)
            print('G=%-7s q=%-3d fans=%-3d hits=%s L-ok=%s%s' % (G, q, len(fans), row['hits'][:8], r['ok'],
                  '' if r['ok'] else '  (%s)' % ('degenerate' if r.get('degenerate') else r.get('why', 'pattern/shared'))), flush=True)
    json.dump(out, open('data/limit_census_Q%d.json' % Qmax, 'w'), indent=0, default=str)
    print('→ data/limit_census_Q%d.json' % Qmax)


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 400)


# ---- s979: the FIRST-ORDER (α²) tiling test for limit-DEGENERATE points (extra tight constraints at e*) ----
def degenerate_lift(shape, estar):
    """Every constraint to order A = α² (s979_lift.second_order's expansions). At each fan end, the realised end at order A is the max
    (lower end) / min (upper end) of the first-order root shifts of the constraints tight there at A = 0. The stack tiles at order A iff for
    some e₂ every junction has max(lower roots of the upper fan) = min(upper roots of the lower fan), the top end is 1 and the bottom 0.
    Returns dict(ok, e2, strict) — strict ⇔ at every junction the binding roots are IDENTICAL functions (shared graze or the gluing pair
    solved by e₂) and every other tight constraint has positive first-order slack. ok ∧ strict ⇒ the point lifts at every large a₁ (the
    proof of Theorem L, with (H5) applied at first order)."""
    import sympy as sp
    import lift_check as L
    s, e, A, e2 = sp.symbols('s e A e2')
    E0 = sp.Rational(estar)
    fans = []
    for tok_ in shape:
        cons, _ = L.limit_fan(L.expand(tok_))
        ivs = L.interval(cons, Fr(estar))
        fans.append((tok_, cons, ivs))
    def sym(D):
        k0 = k1 = k2 = 0; p = s
        out = [(s, 'p0>0'), (1 - s, 's<1')]
        for nu, (sg, dl) in enumerate(D, start=1):
            out.append((sg * p, 'dir%d' % nu))
            k0, k1, k2 = 1 - k0 - sg, -k1 + sg, -k2 - 2 * sg * dl
            x = k1 * e + k2
            w = 2 * x - (sp.Rational(2, 3) * x + x ** 3 / 3) * A
            pn = -p + w
            t = (pn - p) / (2 * (1 - x ** 2 * A / 2))
            out.append((1 - t, 't%d<1' % nu)); out.append((1 + t, 't%d>-1' % nu))
            p = pn
        return out
    def root1(g, s0):
        """first-order root shift of g(s; e*+e2 A, A) = 0 near s0: s = s0 + A·(c0 + c1 e2); returns (c0, c1, side) with side = +1 if g
        increases in s (a LOWER bound: s > root) else −1."""
        G = sp.expand(sp.series(sp.expand(g.subs(e, E0 + e2 * A)), A, 0, 2).removeO())
        g0 = G.coeff(A, 0); g1 = G.coeff(A, 1)
        a = sp.diff(g0, s)
        if a == 0: return None
        sh = sp.expand(-g1.subs(s, s0) / a)
        return (sh.coeff(e2, 0), sh.coeff(e2, 1), 1 if a > 0 else -1)
    ends = []                                               # per fan: lower roots at lo, upper roots at hi
    for tok_, cons, (lo, hi) in fans:
        S = dict((lab, g) for g, lab in sym(L.expand(tok_)))
        lows, ups = [], []
        for g0_, lab in cons:
            for pt, bucket in ((lo, lows), (hi, ups)):
                if g0_.at(pt, Fr(estar)) == 0 and g0_.s != 0:
                    r = root1(S[lab], sp.Rational(pt))
                    if r and ((r[2] > 0) == (bucket is lows)): bucket.append((lab, r[0], r[1]))
        ends.append((lows, ups))
    # candidate e2 from all pairwise equalities across junctions
    J = len(fans)
    cands = set()
    for i in range(J - 1):
        for (_, a0, a1) in ends[i][0]:
            for (_, b0, b1) in ends[i + 1][1]:
                if a1 != b1: cands.add(sp.nsimplify((b0 - a0) / (a1 - b1)))
    for (_, a0, a1) in ends[0][1] + ends[-1][0]:
        if a1 != 0: cands.add(sp.nsimplify(-a0 / a1))
    def val(r, x): return r[1] + r[2] * x
    for x in sorted(cands, key=lambda z: float(z)):
        ok = True; strict = True
        for i in range(J - 1):
            Lm = max(val(r, x) for r in ends[i][0]); Um = min(val(r, x) for r in ends[i + 1][1])
            if Lm != Um: ok = False; break
            bl = [r for r in ends[i][0] if val(r, x) == Lm]; bu = [r for r in ends[i + 1][1] if val(r, x) == Um]
            if not all((r[1], r[2]) == (bl[0][1], bl[0][2]) for r in bl + bu): strict = False
        if ok:
            top = min(val(r, x) for r in ends[0][1]); bot = max(val(r, x) for r in ends[-1][0])
            ok = top == 0 and bot == 0                       # shifts of the fixed ends s = 1, s = 0
            if ok:
                for b in (ends[0][1], ends[-1][0]):
                    tight = [r for r in b if val(r, x) == 0]
                    if not all((r[1], r[2]) == (tight[0][1], tight[0][2]) for r in tight): strict = strict and len(set((r[1], r[2]) for r in tight)) <= 2
        if ok: return dict(ok=True, e2=str(x), strict=strict, kappa=float(x) * math.pi ** 2 / 8)
    return dict(ok=False)
