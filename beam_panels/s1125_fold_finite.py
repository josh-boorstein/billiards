"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1125_fold_finite.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1125 — the FOLD CELLS of the K = −1 region at every finite panel, in closed form ([FOLD-FINITE]); step 1 of the user's s1125 plan
(exact boundary formulas for the large constant-word regions, and the map carrying them to T_G's lines).

OBJECT. G ∈ (0, ½), e = 2G, panel m ≥ 1, α = π/(2m + e), U_y := sin(yα)/sin α. The fold word W_i (4i + 2 hits, fan-cons convention
of `s1012_lift_threshold.fan_cons`: k1' = −k1 + sg, k2' = −k2 − 2 sg δ, x = k1 e + k2, p0 = s) has (k1, k2) =
(1,0),(0,2),(1,2),(0,4),…,(0,2i),(1,2i),(0,2i),(1,2i−2),(0,2i−2),…,(1,0),(0,0) — [CF-SELFSIM] (R)'s rung i in T_G.
CLAIM ([FOLD-FINITE]). If m ≥ 2i + 1 and s_{i+1} > 0, the cell of W_i at panel m is exactly (s_{i+1}, s_i), where
    s_i(e; α) = [4 cot α · sin(iα) · sin(eα/2) · cos((i − 1 + e/2)α) − sin((2i − 1)α)] / sin α       (s_0 = 1),
→ 1 − 2i + 2ie = 1 − iσ as α → 0 (T_G's rung boundary). The cells are REVERSED IN PLACE: the descent at s is the climb at
s* = s_i + s_{i+1} − s.
PROOF (hand, s1125; written in general_triangles.md §s1125 (2); AUDITED s1125, audits/s1125_audit_fold_finite.md: 0 F, 0 G). (W) With cos(xα) > 0, |t_ν| < 1 ⇔ U_{x−1} < p_{ν−1} < U_{x+1} ⇔
U_{x−1} < p_ν < U_{x+1} (2 cot α sin(xα) = U_{x+1} + U_{x−1}); all sg = +1, so dir_ν is p_{ν−1} > 0, implied by the windows except
p_0 = s > 0 and p_{4i+1} > 0. (C) Climb: p_{2j−1} = Φ_j − s, p_{2j} = s − Φ_j + b_j, Φ_j = Σ_{k<j} a_k − Σ_{1≤k<j} b_k, a_k = 2cos α U_{e+2k},
b_k = 2cos α U_{2k}; Φ_j = 4 cos α sin(jα) cos((j − 1 + e/2)α) sin(eα/2)/sin²α; windows p_{2j−1} ∈ (U_{2j−1}, U_{e+2j−1}),
p_{2j} ∈ (U_{e+2j−1}, U_{2j+1}). Upper ends both give s < s_j := Φ_j − U_{2j−1}. (T) p_{2i+1} = Φ_{i+1} − s ∈ (U_{e+2i−1}, U_{2i+1}): the
upper end is s > s_{i+1} (binding). (R) Descent: with K = i − k + 1, p_{2i+2k} = −s* + Φ_K = p_{2K−1}(s*), p_{2i+2k+1} = s* − Φ_{K−1} +
b_{K−1} = p_{2K−2}(s*), Ψ := 2Φ_i + a_i − 2b_i = s_i + s_{i+1}, windows equal ⇒ descent(s) ⇔ climb(s*); p_{4i+1} > 0 ⇔ s* > 0.
(M) D_l := s_l − s_{l+1} = 2[sin((2l+1)α) − cos α sin((e+2l)α)]/sin α > 0 for (e + 2l)α < π/2. (S) The remaining lower bounds
β_j := Φ_j − U_{e+2j−1}, δ_j := Φ_j − b_j + U_{e+2j−1}: g(j) := s_{i+1} − β_j satisfies s_{i+1} − δ_j = g(j + 1), g(1) = s_{i+1} − U_{e−1} > 0,
g(i+1) = U_{e+2i+1} − U_{2i+1} ≥ 0 ⇔ 2i + 1 ≤ m, and g(j+1) − g(j) = 2 cos α U_{2j} − 2 U_{e+2j−1} has the sign of
cot(2jα) sin((1−e)α) − 2 sin((1 − e/2)α) sin(eα/2) — ONE sign change (+ → −) — so g is unimodal and > 0 on 1 … i. The turn's
other end is s < s_i + g(i+1). For integer m, (e + 2i)α < π/2 ⇔ m ≥ 2i + 1. ∎
PRE-REGISTERED checks (s1125, before this keeper ran; the scratch `data/scratch/s1125/foldcheck.py` had already found 0/32 624).
  (A) closed form = the exact constraint interval (all 12i + 8 constraints, fan_cons convention) at every (G, m, i) of the grid with
      m ≥ 2i + 1, s_{i+1} > 0: tolerance 1e−10. (B) the reversal identities (R) to 1e−11 at a launch inside each cell. (C) g's
      unimodality: sign changes of the increment ≤ 1 on every row. Controls (must FIRE): (c1) drop s_{i+1} > 0 — rows with
      s_{i+1} ≤ 0 < s_i must mismatch; record whether their cell is (0, s_i + s_{i+1}), empty if that is ≤ 0 [MEASURED, not claimed]; (c2) the T_G line
      1 − iσ in place of s_i must miss at finite m.
  Also reported: the panel thresholds G_i(m) (s_i(2G; α) = 0, where rung i − 1 stops being complete) vs T_G's G_i = ½ − 1/(4i),
      and κ_i := m²(G_i(m) − G_i) (↓audit s1125: the limit is approached as κ_i/(m + G_i)², an O(1/m) lag in m²(·)).
PRIOR ART: [CF-SELFSIM] (R) (T_G rungs, a direct rung computation); [TG-BRIDGE] (§s666 (1)(ii): every admissible word's exact cell is
  a closed-form trig interval — this is its summed closed form for one family, plus which constraints bind); §s663 (12) (the O(1/a₁²)
  shift of every boundary — the second-order term of s_i); [Z-EXT] (fold cells reversed in place, T_G); rulings.py --grep "fold
  cell" / dirichlet / "closed form" → nothing on the finite rung family; grep of the form "sin(eα/2)" / "U_{e+2" → none.
DATA: data_index --grep fold → no finite-panel rung table.
Usage: probes/s1125_fold_finite.py → data/s1125_fold_finite.json
"""
import json, math, sys
import numpy as np

OUT = 'data/s1125_fold_finite.json'


def U(y, a):
    return math.sin(y * a) / math.sin(a)


def s_i(i, e, a):
    if i == 0:
        return 1.0
    return (4 / math.tan(a) * math.sin(i * a) * math.sin(e * a / 2) * math.cos((i - 1 + e / 2) * a) - math.sin((2 * i - 1) * a)) / math.sin(a)


def Phi(j, e, a):
    return 4 * math.cos(a) * math.sin(j * a) * math.cos((j - 1 + e / 2) * a) * math.sin(e * a / 2) / math.sin(a) ** 2


def word(i):
    ks = []
    for j in range(1, i + 1):
        ks += [(1, 2 * j - 2), (0, 2 * j)]
    ks += [(1, 2 * i), (0, 2 * i)]
    for j in range(i, 0, -1):
        ks += [(1, 2 * j - 2), (0, 2 * j - 2)]
    return ks


def constraints(i, e, a):
    """all constraints (A, B): A s + B > 0 of W_i at (e, α) — fan_cons verbatim (sg from k1' = −k1 + sg)."""
    ks = word(i)
    out = [(1.0, 0.0), (-1.0, 1.0)]
    ps, pc, k1 = 1.0, 0.0, 0
    for (k1n, k2n) in ks:
        sg = k1n + k1
        assert sg in (1, -1)
        out.append((sg * ps, sg * pc))
        x = k1n * e + k2n
        c = math.cos(x * a)
        if c <= 0:
            return None
        w = 2 / math.tan(a) * math.sin(x * a)
        nps, npc = -ps, -pc + w
        ts, tc = (nps - ps) / (2 * c), (npc - pc) / (2 * c)
        out.append((-ts, 1 - tc)); out.append((ts, 1 + tc))
        ps, pc, k1 = nps, npc, k1n
    return out


def interval(C):
    lo = max(-B / A for A, B in C if A > 0)
    hi = min(-B / A for A, B in C if A < 0)
    return lo, hi


def orbit_p(i, e, a, s):
    ks = word(i); p = s; ps = [p]
    for (k1n, k2n) in ks:
        p = -p + 2 / math.tan(a) * math.sin((k1n * e + k2n) * a); ps.append(p)
    return ps


def grid():
    rng = np.random.default_rng(11252)
    Gs = list(rng.uniform(0.25, 0.5, 300)) + [0.5 - (1 / c + d) / 4 for c in range(2, 50) for d in (1e-3, 1e-5, -1e-3, -1e-5)]
    Gs += list(rng.uniform(0.02, 0.25, 30))                 # below ¼: the claim is vacuous or i = 0 only
    return [G for G in Gs if 0 < G < 0.5]


def main():
    ms = (1, 2, 3, 4, 5, 6, 8, 12, 16, 24, 48, 96, 400, 2000)
    A = dict(n=0, bad=0, worst=0.0); B = dict(n=0, worst=0.0); Cc = dict(rows=0, multi=0)
    c1 = dict(n=0, mismatch=0, clipped_law=0, clipped_law_bad=[]); c2 = dict(n=0, miss=0)
    for G in grid():
        e = 2 * G
        for m in ms:
            a = math.pi / (2 * m + e)
            i = 0
            while 2 * i + 1 <= m:
                si, si1 = s_i(i, e, a), s_i(i + 1, e, a)
                if si <= 0:
                    break
                C = constraints(i, e, a)
                lo, hi = interval(C)
                if si1 > 0:
                    A['n'] += 1
                    err = max(abs(lo - si1), abs(hi - si))
                    A['worst'] = max(A['worst'], err)
                    if err > 1e-10:
                        A['bad'] += 1
                    # (B) reversal at an interior launch
                    s = si1 + 0.37 * (si - si1); ss = si + si1 - s
                    P = orbit_p(i, e, a, s)
                    for k in range(1, i + 1):
                        K = i - k + 1
                        r1 = P[2 * i + 2 * k] - (-ss + Phi(K, e, a))
                        bK = 2 * math.cos(a) * U(2 * (K - 1), a)
                        r2 = P[2 * i + 2 * k + 1] - (ss - (Phi(K - 1, e, a) if K > 1 else 0.0) + bK)
                        B['worst'] = max(B['worst'], abs(r1), abs(r2)); B['n'] += 1
                    # (C) unimodality of g's increment
                    if i >= 2:
                        incs = [2 * math.cos(a) * U(2 * j, a) - 2 * U(e + 2 * j - 1, a) for j in range(1, i + 1)]
                        ch = sum(1 for u, v in zip(incs, incs[1:]) if (u > 0) != (v > 0))
                        Cc['rows'] += 1; Cc['multi'] += ch > 1 or (ch == 1 and incs[0] < 0)
                    # (c2) T_G line in place of s_i
                    c2['n'] += 1
                    if abs(hi - (1 - i * (2 - 2 * e))) > 1e-10:
                        c2['miss'] += 1
                else:
                    c1['n'] += 1
                    if abs(lo - si1) > 1e-10 or abs(hi - si) > 1e-10:
                        c1['mismatch'] += 1
                    law = (max(0.0, si1), si + si1) if si + si1 > 0 else None      # None: the law says EMPTY
                    if (law and hi > lo and abs(lo - law[0]) < 1e-10 and abs(hi - law[1]) < 1e-10) or (law is None and hi <= lo):
                        c1['clipped_law'] += 1
                    elif len(c1['clipped_law_bad']) < 8:
                        c1['clipped_law_bad'].append((G, m, i, lo, hi, si1, si))
                i += 1
    # thresholds: G_i(m) solving s_i(2G; π/(2m + 2G)) = 0 by bisection near ½ − 1/(4i)
    thr = {}
    for i in (1, 2, 3, 4, 5, 8):
        Ginf = 0.5 - 1 / (4 * i); row = []
        for m in (2 * i + 1, 4 * i, 16 * i, 64 * i, 256 * i):
            f = lambda G: s_i(i, 2 * G, math.pi / (2 * m + 2 * G))
            lo_, hi_ = 0.25 + 1e-12, 0.5 - 1e-12
            if f(lo_) * f(hi_) > 0:
                row.append((m, None)); continue
            for _ in range(200):
                mid = (lo_ + hi_) / 2
                if f(lo_) * f(mid) <= 0: hi_ = mid
                else: lo_ = mid
            row.append((m, (lo_ + hi_) / 2, m * m * ((lo_ + hi_) / 2 - Ginf)))
        thr[i] = dict(G_inf=Ginf, rows=row)
    res = dict(A=A, B=B, C=Cc, c1=c1, c2=c2, thresholds=thr)
    json.dump(res, open(OUT, 'w'), indent=1)
    ok = A['bad'] == 0 and B['worst'] < 1e-11 and Cc['multi'] == 0 and c1['mismatch'] > 0 and c2['miss'] > 0
    print('(A) closed form = exact cell: %d/%d (worst %.1e)' % (A['n'] - A['bad'], A['n'], A['worst']))
    print('(B) reversal identities: %d checks, worst %.1e' % (B['n'], B['worst']))
    print('(C) g increment single sign change (+ then -): %d/%d rows' % (Cc['rows'] - Cc['multi'], Cc['rows']))
    print('(c1) s_{i+1} <= 0 rows: %d, mismatch %d (FIRES), clipped law (max(0,s_{i+1}), s_i+s_{i+1}) holds on %d' % (
        c1['n'], c1['mismatch'], c1['clipped_law']))
    for b in c1['clipped_law_bad'][:4]: print('     clipped-law miss:', ['%.6g' % v for v in b])
    print('(c2) T_G line in place of s_i misses: %d/%d (FIRES)' % (c2['miss'], c2['n']))
    for i, t in thr.items():
        print('  threshold i=%d G_inf=%.5f:' % (i, t['G_inf']), ' '.join('m=%d kappa=%.4f' % (r[0], r[2]) if r[1] else 'm=%d none' % r[0] for r in t['rows']))
    print('ALL_OK' if ok else 'FAIL')


if __name__ == '__main__':
    main()
