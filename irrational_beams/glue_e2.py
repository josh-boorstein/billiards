"""[Deposit] Corollary 5.1 (e_2 from the word) against the itinerary-sum e_2 of the correspondence paper at every class point of scale -1 with
Q <= 40 (79) and of scales 0, 1 with digit sum <= 13 (124); control Lambda(x) -> x^3/3; Remark 3.8 (JRJ.R = R.Z) symbolically with
its control. Also imported by glue_fig_tiling.py (word_m1). Paper: "Irrational right triangles with finitely many perpendicular
beams: the angle equations of a continued-fraction class are matrix products" (the gluing note, in preparation). Research name:
probes/s1115_glue_e2.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under irrational_beams/) and this
paragraph. Run through run_glue.py.

s1115 — gluing note referee R4: Theorem L's second-order coefficient e2 read off the word (glue.tex Corollary cor:e2).

STATEMENT (checked here). Write the alternating sum of the cells' exponential sums (glue Theorems 1, 2) as
V = sum_{k,l} v_{kl} w^k z^l. With e* = 2G*, x_{kl} = k e* + 2l and Lam(x) = x(x^2 + 2)/3:
  (i)  sum v_{kl} k = +-q/4  (q = denominator of G*; from T = +-gamma and gamma'(e*) = q/2, beamcorr lem:classcells (2));
  (ii) sum v_{kl} x_{kl} = -1/2 (T(e*, 0) = 0);
  (iii) e2 = sum v_{kl} Lam(x_{kl}) / (2 sum v_{kl} k)   (Taylor: cot a sin(xa) = x - Lam(x) a^2 / 2 + O(a^4); IFT).
REFERENCE: the itinerary-sum e2 of beamcorr thm:striplift (probes/s1106_e2_digit_poly.e2_at, itself checked against
  s979_lift.second_order). Scale -1: every class point with Q <= QMAX, the word in the basis (e_z, u)
  (B = [[z,1],[0,1]], Z = [[-z,-1],[2z(z+1),2z+1]], u = (0,1)). Scales 0, 1: probes/s1107_glue_k.formula (Theorem 4.1) with z
  symbolic, on every tail of digit sum <= KSUM.
COULD FAIL: a sign or normalisation slip between T and gamma (e2 is sign-independent, (i) is not), or a missing |k| >= 2 term at K >= 0.
CONTROL (must fire): Lam replaced by x^3/3 (the cot a cos-factor dropped) gives a different e2 on every row.
ALSO glue rem:whyZ (referee R10): JRJ.R = R.Z on (U, kappa, K+), symbolic; control: the flip with K- and K+ swapped.
PRIOR ART: rulings.py 'e2' / 'N_2' / 'second-order coefficient' -> nothing on e2 from the word; general_triangles.md §s1106 (2)
  (q^4 e2 polynomial in each digit, MEASURED), §s1106b (5)(ii) (e2 "read off one explicit function", not carried out);
  beamcorr cor:STlift (the (ST) row), cor:cornerslift (corners, not class points).
DATA: data_index.py --grep e2 -> no store column for Theorem L's e2 (unrelated 'E2' keys); data/scratch/s1115/e2_class_rows.json
  (the scale -1 rows of this session's exploration, regenerated here).
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1115_glue_e2.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import sys
from fractions import Fraction as Fr
from math import gcd

import sympy as sp

from e2_digit_poly import e2_at, G_of
import glue_k as GK

QMAX, KSUM = 40, 13
z = sp.symbols('z')
Bm = sp.Matrix([[z, 1], [0, 1]]); Zm = sp.Matrix([[-z, -1], [2 * z * (z + 1), 2 * z + 1]]); u = sp.Matrix([0, 1])


def fword(X, c):
    for _ in range(c): X = u - Bm * X
    return sp.expand(X)


def word_m1(cs):
    n = len(cs) // 2
    X = fword(sp.zeros(2, 1), 1)
    for i in reversed(range(n)):
        X = fword(Zm ** (cs[2 * i + 1] // 4) * X, cs[2 * i])
    a, b = X
    return {0: sp.expand(2 * z * a + b), 1: sp.expand(-(1 + z) * a - b)}


def cf(x):
    out = []
    while True:
        a = x.numerator // x.denominator; out.append(a); x -= a
        if x == 0: return out
        x = 1 / x


def class_m1(qmax):
    pts = []
    for Q in range(2, qmax + 1):
        for P in range(1, Q):
            if gcd(P, Q) != 1: continue
            d = cf(Fr(P, Q))[1:]
            for dd in (d, d[:-1] + [d[-1] - 1, 1] if d[-1] > 1 else None):
                if dd is None or len(dd) % 2: continue
                ev = dd[1::2]
                if all(x % 4 == 0 for x in ev[:-1]) and ev[-1] % 4 == 1: pts.append(dd)
    return pts


def e2_from(Vk, G, control=False):
    e = 2 * G; s1 = Fr(0); sk = 0; sl = Fr(0)
    for k, Pk in Vk.items():
        for (l,), v in sp.Poly(Pk, z).terms():
            v = int(v); x = k * e + 2 * l
            s1 += v * x; sk += v * k
            sl += v * (x ** 3 / 3 if control else x * (x * x + 2) / 3)
    return s1, sk, sl / (2 * sk)


def main():
    rows = ok = ctrl = 0; bad = []
    pts = [(-1, cs) for cs in class_m1(QMAX)] + [(K, dg) for K in (0, 1) for dg in GK.tails(KSUM)]
    for K, dg in pts:
        G = G_of(K, dg); q = G.denominator
        if K == -1:
            Vk = word_m1(dg)
        else:
            raw, _ = GK.formula(K, dg, z)
            Vk = {k: sp.expand(sp.cancel(sp.expand(sp.cancel(v)) * z ** 0)) for k, v in raw.items()}
            Vk = {k: sp.expand(sp.cancel(v)) for k, v in Vk.items()}
        s1, sk, e2 = e2_from(Vk, G)
        ref = e2_at(K, dg)['e2']
        rows += 1
        good = (s1 == Fr(-1, 2)) and (abs(sk) * 4 == q) and (e2 == ref)
        ok += good
        if not good: bad.append((K, dg, str(s1), sk, q, str(e2), str(ref)))
        ctrl += e2_from(Vk, G, control=True)[2] != ref
    from collections import Counter
    print('rows per scale', dict(Counter(K for K, _ in pts)))
    print(f'rows {rows}: (i)-(iii) hold on {ok}/{rows}; control fires on {ctrl}/{rows}')
    for b in bad[:5]: print('  FAIL', b)
    # glue rem:whyZ (referee R10): JRJ.R = R.Z on the statistics (U, kappa, K+); control: the flip with I- for I+ (J -> J')
    R = sp.Matrix([[z, 1, 0], [0, 1, 0], [z * (z - 1), z, 0]]); J = sp.Matrix([[1, 0, 0], [1 + z, 0, -1], [1 + z, -1, 0]])
    Jbad = sp.Matrix([[1, 0, 0], [1 + z, -1, 0], [1 + z, 0, -1]])
    why = sp.simplify(J * R * J * R[:, :2] - R[:, :2] * Zm) == sp.zeros(3, 2)
    whyc = sp.simplify(Jbad * R * Jbad * R[:, :2] - R[:, :2] * Zm) != sp.zeros(3, 2)
    print(f'rem:whyZ  JRJ.R = R.Z: {why}; control (swapped flip) fails: {whyc}')
    return 0 if ok == rows and ctrl == rows and why and whyc else 1


if __name__ == '__main__':
    sys.exit(main())
