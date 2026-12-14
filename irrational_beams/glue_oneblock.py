"""[Deposit] Corollary 5.2 (one block): 96Q^3 e_2 symbolically in c and m_1, against the itinerary sum at 16 points, the sign criterion at
every c <= 40, m_1 < 4c^3 + 50; control B X* frozen at z = 1; Remark 6.3 (V_1(0) = +-1 on every word n <= 2, c <= 3, m_i <= 2;
P_m's extreme coefficients). Paper: "Irrational right triangles with finitely many perpendicular beams: the angle equations of a
continued-fraction class are matrix products" (the gluing note, in preparation). Research name: probes/s1116_glue_oneblock.py,
copied verbatim except imports (deposit names), paths (data/ and figs/ under irrational_beams/) and this paragraph. Run through
run_glue.py.

s1116 — gluing note referee B5: Theorem L's e2 on the one-block row, closed form and sign (glue Corollary cor:oneblock).

PRE-REGISTERED.
STATEMENT (checked here). For theta* = [0; c, 4m + 1] = P/Q (c >= 1, m >= 0; P = 4m + 1, Q = cP + 1):
  96 Q^3 e2 = c[4Q(4Q^2 + 4Q + 7) - P^2(P^2 + 8Q - 3)] + 18Q,
derived SYMBOLICALLY (c, m symbols) from glue cor:e2's W-moments, W = B^c Z^m B X*, z = e^t; mu_10 = -Q.
Sign: f(d) := 96Q^3 e2 with d = P has coefficients (-c, 16c^4 - 8c^2, 64c^3 - 5c, 108c^2 + 18c, 60c + 18) in d; with
b = 16c^3 - 8c: f(b) > 0, f(b + 5) < 0 (c >= 2), f(b + 1) > 0 iff c <= 4. Hence for c >= 2: e2 > 0 iff m < 4c^3 - 2c,
or m = 4c^3 - 2c and c <= 4; for c = 1: e2 > 0 iff m <= 3.
REFERENCE (independent): the itinerary-sum e2 of beamcorr thm:striplift, probes/s1106_e2_digit_poly.e2_at.
COULD FAIL: a slip in the W-moment formula (s1116 repair of cor:e2), the series expansion, or the sign bounds.
CONTROL (must fire): B X* frozen at its z = 1 value (1/4, 1/2) (a plausible slip: dropping its analytic z-dependence) changes
  the symbolic e2 (differs from e2_at on every row). NOT Lambda -> x^3/3: on W the x-moment is 0 (T(e*, 0) = 0), so that
  control cannot fire here (it fired in s1115_glue_e2 on V, whose x-moment is -1/2).
PRIOR ART: general_triangles.md §s1115 (3) (the law, MEASURED: interpolation on 72 grid points + 4 held out); §s989 (1)
  (e2 > 0 FALSE on the class, sign flip on [0; 1, c'] between 13 and 17, MEASURED); rulings.py 'sign of e2' -> none;
  [NCYL-785] (no closed form beyond one block).
DATA: data_index.py --grep e2 -> no store column (s1115); the law is regenerated here, nothing stored.
ALSO glue rem:unit (referee B6): V_1(0) = +-1 for every K = -1 word, so P_m (degree 2m + 1) has extreme coefficients
  V_1(0), -V_1(0) for m > deg V_0; checked on every word n <= 2, c <= 3, m_i <= 2 (63 words) and P_m built at m = deg + 1 on six
  words up to n = 3. CONTROL (must fire): V_0(0) in place of V_1(0) is 0 on some word.
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1116_glue_oneblock.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
from fractions import Fraction as Fr

import sympy as sp

from e2_digit_poly import e2_at

t, c, m, l = sp.symbols('t c m l')


def symbolic_e2(control=False):
    z = sp.exp(t)
    qint = lambda k: (sp.exp(k * t) - 1) / (sp.exp(t) - 1)
    Bc = sp.Matrix([[sp.exp(c * t), qint(c)], [0, 1]])                 # basis (e_z, u)
    Zm = sp.eye(2) + qint(m) * sp.Matrix([[-(1 + z), -1], [2 * z * (1 + z), 2 * z]])
    BXs = sp.Matrix([sp.Rational(1, 4) if control else 1 / (2 * (1 + z)), sp.Rational(1, 2)])   # B X* = u - X* in the basis
    w = Bc * Zm * BXs
    W = w[0] * sp.Matrix([2 * z, -(1 + z)]) + w[1] * sp.Matrix([1, -1])
    mu = {}
    for k in (0, 1):
        ser = sp.series(W[k], t, 0, 4).removeO()
        for j in range(4):
            mu[(k, j)] = sp.simplify(sp.factorial(j) * ser.coeff(t, j))
    P = 4 * m + 1; Q = c * P + 1; es = 1 - sp.Rational(1, 2) * P / Q
    num = 0
    for k in (0, 1):
        x = k * es + 2 * l
        lam = (x ** 3 + 2 * x) / 3
        for (j,), cf in sp.Poly(sp.expand(lam), l).terms():
            num += cf * mu[(k, j)]
    return sp.simplify(num / (2 * mu[(1, 0)])), sp.simplify(mu[(1, 0)] + Q), P, Q


def f_sign(cv, d):
    Q = cv * d + 1
    return cv * (4 * Q * (4 * Q ** 2 + 4 * Q + 7) - d ** 2 * (d ** 2 + 8 * Q - 3)) + 18 * Q


def main():
    e2, mu_chk, P, Q = symbolic_e2()
    assert mu_chk == 0, mu_chk
    law = c * (4 * Q * (4 * Q ** 2 + 4 * Q + 7) - P ** 2 * (P ** 2 + 8 * Q - 3)) + 18 * Q
    assert sp.simplify(sp.expand(96 * Q ** 3 * e2 - law)) == 0
    print('symbolic: 96Q^3 e2 = law identically; mu_10 = -Q')
    e2c, _, _, _ = symbolic_e2(control=True)
    pts = [(cv, mv) for cv in (1, 2, 3) for mv in (0, 1, 2, 3)] + [(1, 4), (1, 5), (2, 28), (2, 29)]
    ok = fired = 0
    for cv, mv in pts:
        ref = e2_at(-1, [cv, 4 * mv + 1])['e2']
        val = Fr(str(sp.nsimplify(e2.subs({c: cv, m: mv}))))
        valc = Fr(str(sp.nsimplify(e2c.subs({c: cv, m: mv}))))
        ok += (val == ref); fired += (valc != ref)
    print('vs itinerary-sum e2_at: %d/%d agree; control fires %d/%d' % (ok, len(pts), fired, len(pts)))
    assert ok == len(pts) and fired == len(pts)
    # sign: the hand bounds, and the criterion on every row c <= 40, m <= 4c^3 + 49 (exact integers)
    for cv in range(2, 41):
        b = 16 * cv ** 3 - 8 * cv
        assert f_sign(cv, b) > 0 and f_sign(cv, b + 5) < 0 and (f_sign(cv, b + 1) > 0) == (cv <= 4)
    assert f_sign(1, 13) > 0 > f_sign(1, 17)
    n = 0
    for cv in range(1, 41):
        T = 4 * cv ** 3 - 2 * cv
        for mv in range(0, 4 * cv ** 3 + 50):
            pred = (mv <= 3) if cv == 1 else (mv < T or (mv == T and cv <= 4))
            s = f_sign(cv, 4 * mv + 1)
            assert s != 0 and (s > 0) == pred, (cv, mv)
            n += 1
    print('sign criterion: %d rows (c <= 40), 0 mismatches; bounds f(b) > 0 > f(b+5), f(b+1) > 0 iff c <= 4: ok' % n)



def unit_check():
    import itertools
    z = sp.symbols('z')
    B = sp.Matrix([[-(1 + 3 * z), -2 * z * (1 + z)], [2 * (1 + z), z * (z + 3)]]) / (z - 1)
    u = sp.Matrix([1, -1]); Z = sp.diag(1, z)

    def word(cs, ms):
        V = u
        for cv, mv in reversed(list(zip(cs, ms))):
            V = (Z ** mv * V).applyfunc(sp.expand)
            for _ in range(cv):
                V = (u - B * V).applyfunc(sp.cancel)
        return [sp.Poly(sp.expand(x), z) for x in V]
    words = [(cs, ms) for n in (1, 2) for cs in itertools.product(range(1, 4), repeat=n)
             for ms in itertools.product(range(0, 3), repeat=n) if not (n == 2 and ms[0] == 0)]
    zero0 = 0
    for cs, ms in words:
        V0, V1 = word(cs, ms)
        assert V1.eval(0) in (1, -1), (cs, ms)
        zero0 += (V0.eval(0) == 0)
    assert zero0 > 0                                   # control fires
    for cs, ms in [((1,), (1,)), ((2,), (0,)), ((3,), (2,)), ((1, 2), (2, 1)), ((2, 1), (1, 0)), ((1, 1, 2), (1, 2, 0))]:
        V0, V1 = word(cs, ms); mm = max(V0.degree(), V1.degree()) + 1
        X = lambda zz: V0.as_expr().subs(z, zz) - zz ** (-mm) * V1.as_expr().subs(z, zz)
        Pm = sp.Poly(sp.expand(sp.expand((z + 1) * (X(z) - X(1 / z)) + z - 1) * z ** mm), z)
        co = Pm.all_coeffs(); v = V1.eval(0)
        assert Pm.degree() == 2 * mm + 1 and co[0] == v and co[-1] == -v, (cs, ms)
    print('rem:unit: V_1(0) = +-1 on %d words (control: V_0(0) = 0 on %d); P_m extremes V_1(0), -V_1(0) on 6 words' % (len(words), zero0))


if __name__ == '__main__':
    main()
    unit_check()
