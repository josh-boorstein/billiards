"""[Deposit] Theorem 4.2 (every scale): the closed form against the direct alternating sum at every class point of scales 0, 1, 2 with digit
sum <= 15 (run with 15: 357 points), the per-cell formula, Phi_K symbolically, the gluing roots in floating point, and the
controls (without Phi_K, without s_A). Also imported by glue_e2.py. Paper: "Irrational right triangles with finitely many
perpendicular beams: the angle equations of a continued-fraction class are matrix products" (the gluing note, in preparation).
Research name: probes/s1107_glue_k.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under
irrational_beams/) and this paragraph. Run through run_glue.py.

s1107 — [GLUE-PRODUCT] at EVERY scale K >= 0, derived from the K = -1 proof (general_triangles.md §s1107b): the offset b and
the descent constants of §s1106b (6) in closed form, and the fitted prefix A_{K,a1} = (Z - T_K(B + Z))(-B)^{(a1-1)/2} derived.

STATEMENT (checked here). xi* = [c; a1, ..., an] in the class (n odd, a1 odd, a2..an even), c = c_K = (K+2)(K+3) - 1, z formal.
W := Z^{a2/2} f^{a3/2} ... f^{an/2}(0),  f(V) = u - BV,  u = (1, -1),  V^(-1) := f^{(a1+1)/2}(W)  (the K = -1 formula at
[1; a1, ..., an]).  With cells j = 0..N-1 bottom to top and V_k := sum_j (-1)^{N-1-j} sum_{hits nu of cell j, k1 = k} (-1)^nu z^{k2/2}:
  (i)  N = K + M + 2, M = (a1 - 1)/2 + a3/2 + a5/2 + ... + an/2 (the cells of A(theta0) in its window);
  (ii) (V_0, V_1) = Phi_K(V^(-1) - u) + s_A (1 - c, c - 3) + sum_{j<=K} (-1)^{N-1-j} rung_j + top,
       Phi_K: e_z -> e_z + (c - 1)(1 + z)u, u -> u (e_z = (2z, -(1+z))), so Phi_K(V^(-1) - u) = (Z - T_K(B + Z)) f^{(a1-1)/2}(W),
       T_K = (c + 1)/2; s_A = -1 if M odd else 0; rung_0 = u, rung_j = top = (1, -2) on k1 in {0, 1};
  (iii) the components |k1| >= 2 are the ladder constants: per cell above s_K, 4(-1)^lam at k1 = (-1)^{lam+1} lam (2 <= lam <= K+1)
       and 2(-1)^{K+2} at k1 = (-1)^{K+1}(K+2), times s_A; plus the rungs' and top cell's ladders;
  and the gluing equation is -2 cot(alpha) Im[sum_k e^{ik eps} V_k(e^{2i alpha})] = 1 (tiling form, §s1106b (2)).
CHECKS: (S1') the per-cell pair of a cell above s_K = (zU + D + K- + (c-1)H + 1, -(U + D + K- + (c-1)H) - 3) + ladder constants,
  for the walk at theta0 = xi* - c from the virtual launch s' = s + 2e - 4B (exact, random launches); (Phi) symbolic;
  (ii)-(iii) against the direct alternating sum of the cells' exact pairs on every enumerated class point; (glue) the root in e of
  the gluing equation vs the designated-pair gap gamma (s1106_gluing_profile.gamma_rec) at alpha = 0.02, 0.05.
CONTROLS (must fire): without Phi_K (i.e. K = -1's linear part), and without the parity term s_A, (ii) fails.
PRIOR ART: §s1106b (6) (the prefix and the core fitted; b and the descent constants open); T_G III lem:classcells (ascent / core /
  descent; cells above s_K = A(theta0) in its window); rulings.py 'offset' / 'descent constant' -> none.
DATA: none (exact recomputation).
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1107_glue_k.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import math
import random
import sys
from fractions import Fraction as Fr

import sympy as sp

import lift_check as L
from strip_lift import ks
from e2_digit_poly import G_of
from gluing_profile import gamma_rec, word
from glue_proof import simulate, walk, stats
from lift_shapes import shape_of

H_ = Fr(1, 2)


def mv(A, v): return [A[0][0] * v[0] + A[0][1] * v[1], A[1][0] * v[0] + A[1][1] * v[1]]
def Bm(z): d = z - 1; return [[-(1 + 3 * z) / d, -2 * z * (1 + z) / d], [2 * (1 + z) / d, z * (z + 3) / d]]
def f(V, z): BV = mv(Bm(z), V); return [1 - BV[0], -1 - BV[1]]


def V_m1(dg, z):
    V = [z * 0, z * 0]
    for i in range(len(dg) - 1, 0, -1):
        k = dg[i] // 2
        if i % 2 == 0:
            for _ in range(k): V = f(V, z)
        else:
            V = [V[0], z ** k * V[1]]
    for _ in range((dg[0] + 1) // 2): V = f(V, z)
    return V


def Phi(V, c, z):
    U = (V[0] + V[1]) / (z - 1)
    return [V[0] + (c - 1) * (1 + z) * U, V[1] - (c - 1) * (1 + z) * U]


def ladder(top):
    P = {}
    for nu in range(1, 2 * top + 1):
        lam = min(nu, 2 * top - nu); k1 = (-1) ** (nu + 1) * lam
        P[k1] = P.get(k1, 0) + (-1) ** nu
    return P


def acell_const(K):
    P = {}
    for lam in range(2, K + 2):
        k = (-1) ** (lam + 1) * lam; P[k] = P.get(k, 0) + 4 * (-1) ** lam
    k = (-1) ** (K + 3) * (K + 2); P[k] = P.get(k, 0) + 2 * (-1) ** (K + 2)
    return P


def formula(K, dg, z, use_phi=True, use_parity=True):
    c = (K + 2) * (K + 3) - 1
    M = (dg[0] - 1) // 2 + sum(dg[i] // 2 for i in range(2, len(dg), 2))
    N = K + M + 2
    V1 = V_m1(dg, z)
    core = Phi([V1[0] - 1, V1[1] + 1], c if use_phi else 1, z)
    sA = (-1 if M % 2 else 0) if use_parity else 0
    tot = {0: core[0] + sA * (1 - c), 1: core[1] + sA * (c - 3)}
    for k, v in acell_const(K).items(): tot[k] = tot.get(k, 0) + sA * v
    for j in range(K + 1):
        for k, v in ladder(j + 1).items(): tot[k] = tot.get(k, 0) + (-1) ** (N - 1 - j) * v
    for k, v in ladder(K + 2).items(): tot[k] = tot.get(k, 0) + v
    return {k: v for k, v in tot.items() if v != 0}, N


def cells(K, dg):
    G = G_of(K, dg); op, fans, shape = shape_of(G)
    assert op == 0
    return G, [[(w[2], w[3]) for w in ks(L.expand(tok))] for tok in shape[::-1]]


def direct(words, z):
    N = len(words); tot = {}
    for j, W in enumerate(words):
        for i, (k1, k2) in enumerate(W, 1):
            tot[k1] = tot.get(k1, 0) + (-1) ** (N - 1 - j) * (-1) ** i * z ** (k2 // 2)
    return {k: v for k, v in tot.items() if v != 0}


def tails(maxsum):
    out = []
    for n in (1, 3, 5):
        def rec(pref):
            if len(pref) == n:
                if sum(pref) <= maxsum and pref[-1] >= 2: out.append(list(pref))
                return
            opts = range(1, maxsum + 1, 2) if not pref else range(2, maxsum + 1, 2)
            for a in opts:
                if sum(pref) + a <= maxsum: rec(pref + [a])
        rec([])
    return out


def main():
    maxsum = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    random.seed(11072)
    ZS = [Fr(3, 2), Fr(-5, 7)]
    # (S1') per-cell formula
    n1 = 0
    for K, dg in ((0, [3]), (0, [1, 2, 2]), (0, [3, 2, 4]), (1, [3]), (1, [1, 4, 2]), (2, [5]), (2, [1, 2, 2])):
        c = (K + 2) * (K + 3) - 1
        G = G_of(K, dg); e = 2 * G; B = (K + 2) ** 2 * G; sK = (K + 1) * (K + 2) * e; th0 = 1 / (2 * G) - c
        for _ in range(10):
            s = sK + Fr(random.randint(1, 10 ** 6), 10 ** 6) * (4 * B - 1 - sK)
            h = simulate(e, s)
            if h is None: continue
            x0 = (s + 2 * e - 4 * B + 1 - 2 * G) / 2
            vis = walk(th0, x0 / (2 * G) + H_)
            for z in ZS:
                P = {}
                for i, (a, b) in enumerate(h, 1): P[a] = P.get(a, 0) + (-1) ** i * z ** (b // 2)
                U, D, Km, Kp, Hs = stats(th0, vis, z)
                pred = {0: z * U + D + Km + (c - 1) * Hs + 1, 1: -(U + D + Km + (c - 1) * Hs) - 3}
                for k, v in acell_const(K).items(): pred[k] = pred.get(k, 0) + v
                assert {k: v for k, v in P.items() if v} == {k: v for k, v in pred.items() if v}, (K, dg, s)
            n1 += 1
    # (Phi) symbolic: Phi_K(-B) = Z - T_K(B + Z)
    z, c = sp.symbols('z c')
    B = sp.Matrix([[-(1 + 3 * z), -2 * z * (1 + z)], [2 * (1 + z), z * (z + 3)]]) / (z - 1)
    P_ = sp.Matrix([[2 * z, 1], [-(1 + z), -1]])
    Ph = P_ * sp.Matrix([[1, 0], [(c - 1) * (1 + z), 1]]) * P_.inv()
    assert sp.simplify(Ph * (-B) - (sp.diag(1, z) - (c + 1) / 2 * (B + sp.diag(1, z)))) == sp.zeros(2)
    # (ii)-(iii) and the gluing roots
    ok = tot = c1 = c2 = 0; worst = 0.0
    pts = [(K, dg) for K in (0, 1, 2) for dg in tails(maxsum)]
    for K, dg in pts:
        try: G, words = cells(K, dg)
        except AssertionError: continue
        good = True
        for zz in ZS:
            Fm, Nf = formula(K, dg, zz)
            good &= (Fm == direct(words, zz)) and Nf == len(words)
            c1 += formula(K, dg, zz, use_phi=False)[0] != Fm
            c2 += formula(K, dg, zz, use_parity=False)[0] != Fm
        tot += 1; ok += good
        if not good: print('FAIL', K, dg)
        # gluing root: formula curve vs designated-pair gap
        Gg, h, eps, Wg = word(K, dg); e0 = 2 * float(G)
        for a in (0.02, 0.05):
            zc = complex(math.cos(2 * a), math.sin(2 * a))
            def T(ev):
                Fm, _ = formula(K, dg, zc)
                return -2 / math.tan(a) * sum(complex(math.cos(k * ev * a), math.sin(k * ev * a)) * v for k, v in Fm.items()).imag - 1
            g = lambda ev: gamma_rec(K, ev / 2, h, eps, Wg, a)
            w0 = 0.02 * e0
            rT, rg = root(T, e0 - w0, e0 + w0), root(g, e0 - w0, e0 + w0)
            worst = max(worst, abs(rT - rg))
    print(f'(S1\') per-cell formula at K = 0, 1, 2: {n1} launches x {len(ZS)} z')
    print('(Phi) Phi_K(-B) = Z - T_K(B + Z): OK')
    print(f'(ii)-(iii) closed form = direct alternating sum (all k1, and N): {ok}/{tot} class points (K = 0, 1, 2; digit sum <= {maxsum})')
    print(f'(glue) roots in e: formula vs designated-pair gap, alpha = 0.02, 0.05: max |diff| = {worst:.2e}')
    print(f'CONTROLS fire: no Phi_K on {c1}/{2 * tot}; no parity term on {c2}/{2 * tot} (the latter only where M is odd)')
    assert ok == tot and c1 > 0 and c2 > 0 and worst < 1e-8


def root(fn, lo, hi):
    flo = fn(lo)
    assert (flo > 0) != (fn(hi) > 0), 'no sign change'
    for _ in range(80):
        mid = (lo + hi) / 2; fm = fn(mid)
        if (fm > 0) == (flo > 0): lo, flo = mid, fm
        else: hi = mid
    return (lo + hi) / 2


if __name__ == '__main__':
    main()
