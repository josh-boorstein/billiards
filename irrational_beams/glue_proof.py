"""[Deposit] Lemmas 3.3 (pair = walk functional, 169 launches at 7 values of G), 3.1 (D = zU), 3.4 (Ralston step), 3.5 (flip) against direct
computation, Propositions 3.6 and 3.7 symbolically, with the controls (the flip with I- in place of I+, the Ralston step without
the term kappa'). Paper: "Irrational right triangles with finitely many perpendicular beams: the angle equations of a
continued-fraction class are matrix products" (the gluing note, in preparation). Research name: probes/s1107_glue_proof.py, copied
verbatim except imports (deposit names), paths (data/ and figs/ under irrational_beams/) and this paragraph. Run through
run_glue.py.

s1107 — PROOF CHECKS for [GLUE-PRODUCT] (§s1106b; proof §s1107): the pair of every cell at a class point of scale -1 is
B^{c1} Z^{m1} ... (pair of the corresponding cell of the tail), proved through four walk statistics and Ralston's rules.

OBJECTS (z formal; checked at rational z, exact). For the Aaronson-Keane walk at rotation theta in (0, 1) from a start u0 with
tau < oo (visits u_i, heights S_i, S_0 = 0):
  U  = sum over up visits (u_i in (1/2, 1]) of z^{S_i};      D  = sum over down visits of z^{S_i};
  K- = sum over i < tau - 1 with u_i in I-(theta) := (1/2 - theta, 1/2] (mod 1) of z^{S_{i+1}};
  K+ = sum over i < tau - 1 with u_i in I+(theta) := (1 - theta, 1] of z^{S_{i+1}};   H := sum_{1 <= i < tau} z^{S_i}.
LEMMAS CHECKED (each against direct computation; the hand proofs are in general_triangles.md §s1107):
  (L0) for 1/4 < G < 1/2 and a launch s in (0, 1 - vartheta) that closes without climbing, the pair of its cell is
       V = (zU + D + K- + 1, -U - D - K- - 1) for the walk at theta_G = 1/(2G) - 1 from u0 = (s + 1 - 2G)/(4G) + 1/2
       (T_G II lem:firstpairAK (i)-(iv) + T_G I lem:unfold); the top rung s > 1 - vartheta has V = u = (1, -1).
  (L1) D = zU (telescoping of z^{S_{i+1}} - z^{S_i}).
  (L2) Ralston (R2) at 0 < theta < 1/3, start u0 in (1/2, 1]: with the collapsed walk at theta' = theta/(1 - 2theta) from
       pi(u0), (U, K-, K+) = (zU' + K-' + 1, K-', z(U - U')) for u0 <= 1 - theta, and (1, 0, z) for u0 in the rung.
  (L3) flip (D): the walk at 1 - theta from 3/2 - u0 has the same U, D, H and K-_{1-theta} = H - K+_theta,
       K+_{1-theta} = H - K-_theta.
  (S)  symbolic: L R = B L on D = zU (one odd digit = B); L Df R^m Df R = B Z^m L (the block, w = z^m symbolic).
CONTROLS (must fire): (L3) with I- in place of I+ (the first s1107 attempt) fails; (L2) without the K-' term fails.
PRIOR ART: T_G III prop:renorm + App B (Ralston chain carries cells, cut points, closing hits -- not exponential sums);
  [AK26] lem:ralston (arc removal); §s1106b (the formula, measured); rulings.py 'transfer matrix' / 'exponential sum' -> none.
DATA: none (exact recomputation).
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1107_glue_proof.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import math
import random
from fractions import Fraction as Fr

import sympy as sp

H_ = Fr(1, 2)


def walk(theta, u0, cap=4000):
    """visits (u_i, S_i) up to the return; None if no return within cap."""
    u, S, vis = u0, 0, []
    for _ in range(cap):
        vis.append((u, S))
        S += 1 if u > H_ else -1
        if S == 0:
            return vis
        u = (u + theta) % 1 or Fr(1)
    return None


def in_arc(u, a, b):          # u in (a, b] mod 1, 0 < b - a < 1
    return ((u - a) % 1) <= (b - a) and ((u - a) % 1) != 0


def stats(theta, vis, z):
    U = D = Km = Kp = Hs = Fr(0)
    tau = len(vis)
    for i, (u, S) in enumerate(vis):
        Snext = S + (1 if u > H_ else -1)
        if u > H_: U += z ** S
        else: D += z ** S
        if i >= 1: Hs += z ** S
        if i < tau - 1:
            if in_arc(u, H_ - theta, H_): Km += z ** Snext
            if in_arc(u, 1 - theta, Fr(1)): Kp += z ** Snext
    return U, D, Km, Kp, Hs


def simulate(e, s, cap=100000):
    """Definition calc (T_G I def:calc): hits (k1, k2) up to closure."""
    k1 = k2 = 0; p = s; hits = []
    for _ in range(cap):
        g = 1 if p > 0 else -1
        k1n = -k1 + g
        k2n = 2 * math.floor((p - k1n * e) / 2 + H_)
        p = -p + 2 * (k1n * e + k2n); k1, k2 = k1n, k2n
        hits.append((k1, k2))
        if k1 == 0 and k2 == 0:
            return hits
    return None


def pair_hits(hits, z):
    P = [Fr(0), Fr(0)]
    for i, (a, b) in enumerate(hits, 1):
        P[abs(a)] += (-1) ** i * z ** (b // 2)
    return P


def stays(hits):
    return all(abs(a) <= 1 for a, _ in hits)


def main():
    random.seed(1107)
    ZS = [Fr(3, 2), Fr(-5, 7)]
    # (L0) pair = walk functional, on class-point-like G in (1/4, 1/2)
    n0 = 0
    for G in (Fr(17, 44), Fr(45, 116), Fr(7, 24), Fr(31, 80), Fr(5, 13), Fr(29, 76), Fr(3, 10)):
        vt, th = 2 - 4 * G, 1 / (2 * G) - 1
        for _ in range(25):
            s = Fr(random.randint(1, 10 ** 6), 10 ** 6)
            h = simulate(2 * G, s)
            if h is None or not stays(h):
                continue
            for z in ZS:
                if s > 1 - vt:
                    V = [Fr(1), Fr(-1)]
                else:
                    vis = walk(th, (s + 1 - 2 * G) / (4 * G) + H_)
                    U, D, Km, Kp, Hs = stats(th, vis, z)
                    V = [z * U + D + Km + 1, -U - D - Km - 1]
                assert pair_hits(h, z) == V, (G, s)
            n0 += 1
    # (L1)-(L3) on random walks
    n1 = n2 = n3 = 0; ctrl3 = ctrl2 = 0
    for _ in range(400):
        th = Fr(random.randint(1, 3299), 10000)          # theta in (0, 1/3)
        u0 = H_ + Fr(random.randint(1, 10 ** 6), 2 * 10 ** 6)
        vis = walk(th, u0)
        if vis is None:
            continue
        thp = th / (1 - 2 * th)
        for z in ZS:
            U, D, Km, Kp, Hs = stats(th, vis, z)
            assert D == z * U; n1 += 1                                   # (L1)
            # (L3) flip
            visf = [((Fr(3, 2) - u) % 1 or Fr(1), S) for u, S in vis]
            Uf, Df_, Kmf, Kpf, Hf = stats(1 - th, visf, z)
            assert (Uf, Df_, Hf) == (U, D, Hs) and Kmf == Hs - Kp and Kpf == Hs - Km; n3 += 1
            # control: I- in place of I+
            ctrl3 += Kmf != Hs - Km
            # (L2) Ralston
            if u0 > 1 - th:
                assert (U, Km, Kp) == (1, 0, z)
            else:
                visp = walk(thp, (u0 - th) / (1 - 2 * th))                 # collapse pi, normalized; theta' < 1
                if visp is None:
                    continue
                Up, _, Kmp, _, _ = stats(thp, visp, z)
                assert (U, Km, Kp) == (z * Up + Kmp + 1, Kmp, z * (U - Up)), (th, u0)
                n2 += 1
                ctrl2 += U != z * Up + 1
    # (S) symbolic identities
    z = sp.Symbol('z'); w = sp.Symbol('w')
    B = sp.Matrix([[-(1 + 3 * z), -2 * z * (1 + z)], [2 * (1 + z), z * (z + 3)]]) / (z - 1)
    R = sp.Matrix([[z, 1, 0, 1], [0, 1, 0, 0], [z * (z - 1), z, 0, z], [0, 0, 0, 1]])   # on (U, K-, K+, 1), D = zU
    Df = sp.Matrix([[1, 0, 0, 0], [1 + z, 0, -1, -1], [1 + z, -1, 0, -1], [0, 0, 0, 1]])
    L = sp.Matrix([[2 * z, 1, 0, 1], [-(1 + z), -1, 0, -1]])
    assert sp.simplify(Df * Df - sp.eye(4)) == sp.zeros(4)
    assert sp.simplify(L * R - B * L) == sp.zeros(2, 4)
    U2, K2 = sp.symbols('U2 K2')
    y = Df * R * sp.Matrix([U2, K2, 0, 1])
    k = y[1]; U0 = y[0]
    Um = w * U0 + (k + 1) * (w - 1) / (z - 1)                  # R^m on (U, K-): K- fixed, U -> zU + K- + 1
    VG = sp.Matrix([2 * (z + 1) * Um - (k + 1), -(z + 3) * Um + (k + 1)])   # L Df after R^m (m >= 1)
    V2 = L * sp.Matrix([U2, K2, 0, 1])
    assert sp.simplify(VG - B * sp.diag(1, w) * V2) == sp.zeros(2, 1)
    for m in range(1, 6):                                       # the closed form against the matrices
        assert sp.simplify((L * Df * R ** m * Df * R - B * sp.diag(1, z ** m) * L) * sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 0], [0, 0, 1]])) == sp.zeros(2, 3)
    print(f'(L0) pair = walk functional: {n0} launches x {len(ZS)} z')
    print(f'(L1) D = zU: {n1}   (L2) Ralston on (U, K-, K+): {n2}   (L3) flip: {n3}')
    print(f'CONTROLS fire: flip with I- for I+ breaks on {ctrl3}/{n3}; R2 without K-\' breaks on {ctrl2}/{n2}')
    print('(S) L R = B L; L Df R^m Df R = B Z^m L (m symbolic): OK')
    assert ctrl3 > 0 and ctrl2 > 0


if __name__ == '__main__':
    main()
