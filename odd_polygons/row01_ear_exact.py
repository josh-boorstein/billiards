"""[Deposit] Table A.3 row 1, Appendix A.1: the exact one-variable check of the proof of Theorem 5.1. Paper: "Non-periodic perpendicular billiards in rational polygons of every odd denominator N >= 15". Research name: probes/s1076_ear_exact.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under odd_polygons/) and this paragraph. Run through run_all.py; the usage lines below are the research repo's. Bracketed IDs and section marks (§sNNN) refer to the project's internal ledgers.

s1076 keeper (queue s1076-a): THEOREM C OF PAPER O BY HAND — the exact half. In the ear model of §s1076 (the ear T' = V0V1V2 of
S₁(m; x), angles π/2−3θ, 4θ, π/2−θ, θ = mx, with the isosceles half acting as a MIRROR-POINT BASE, §s1076 (1)), trace the two
words W0, W1 exactly: points in Q(i)(z), z = e^{iθ} formal (conj: z -> 1/z, i -> -i), |V0V2| = 1, start on the base in state S6
(angle 6θ, moving toward V0), domains W0: [0, hi0), W1: [hi0, hi1), hi0 = 1/(1 + 2cos2θ), hi1 = 1/(4cos²2θ − 1).
Checks: (1) both words return in direction S6 with shifts +|J1|, −|J0| (a rotation of J by the fraction 4sin²θ); (2) every
realisability condition — each hit parameter s ∈ (0,1) on its side and each ray time t > 0, at both ends of each domain (all are
affine in the start point) — is either identically 0 (a pinned vertex) or a real rational function of z whose irreducible factors
have no zero on the arc 0 < θ < π/14 (exact Sturm count in c = cos θ), and positive at θ = π/28 ⇒ positive on the whole arc.
The factor list (printed) is what the hand proof needs: cos2θ, cos4θ, 2cos2θ ± 1, 2cosθ ± 1, cos5θ/cosθ, cos7θ/cosθ (zero AT π/14,
the edge), 2cos4θ+2cos2θ−1, 4cos4θ−8cos2θ+5, 2cos6θ−6cos4θ+10cos2θ−5.
PRIOR ART: §s1076 (the ear model, first look); §s951/§s952 ([POLY-S1-ALL], [POLY-PI-X]: the computer-assisted proof this replaces);
general_triangles.md §s935 (the 16 formally-zero conditions). DATA: → none.
Usage: python probes/s1076_ear_exact.py   (~2 min)
"""

import _setup  # noqa: F401  (deposit: this directory on the path, cwd = odd_polygons/)
import sympy as sp

z, u = sp.symbols('z u')
I = sp.I


def cj(f):
    return sp.sympify(f).subs(I, -I).subs(z, 1 / z)


def S(k):            # sin kθ
    return (z**k - z**(-k)) / (2 * I)


def C(k):            # cos kθ
    return (z**k + z**(-k)) / 2


def cross(a, b):     # Im(conj(a) b)
    return sp.cancel((cj(a) * b - a * cj(b)) / (2 * I))


V0, V2 = sp.Integer(0), sp.Integer(1)
V1 = sp.cancel(C(1) / S(4) * I * z**-3)            # e^{i(π/2-3θ)} = i z^{-3}
SIDES = {'s0': (V0, V1), 's1': (V1, V2), 'B': (V2, V0)}


def unit(w):
    return sp.cancel(w / sp.sqrt(sp.cancel(w * cj(w))))


E0 = I * z**-3                                    # unit direction of σ0 (V0 -> V1)
E1 = sp.cancel(-I * z**1)                         # unit direction of σ1 (V1 -> V2): angle -(π/2 - θ)... checked below
EB = sp.Integer(-1)                               # unit direction of B (V2 -> V0)
EDIR = {'s0': E0, 's1': E1, 'B': EB}


def reflect(v, side):
    e = EDIR[side]
    return sp.cancel(e * e * cj(v))


def trace(word_sides, u0, v0):
    """word_sides: the sides hit in order, the last 'B' of each visit; mirror re-entry after each 'B'.
    returns list of (label, s, t) with s, t rational in z and affine in u."""
    p, v, out = u0, v0, []
    for k, side in enumerate(word_sides):
        A, Bv = SIDES[side]
        w = Bv - A
        den = cross(w, v)
        t = sp.cancel(cross(w, A - p) / den)
        s = sp.cancel(cross(v, A - p) / den)
        out.append((f"{k}:{side}", s, t))
        p = sp.cancel(p + t * v)
        if side == 'B':
            x = sp.cancel((p + cj(p)) / 2)        # real part
            p = sp.cancel(1 - x)                  # MIRROR point
            v = sp.cancel(cj(v))                  # specular direction (same sense)
        else:
            v = reflect(v, side)
    return out, p, v




def bad_real(bad):
    """a BAD row is genuine unless its only defect is the factors z ± 1 (zeros at θ = 0, π only)."""
    genuine = []
    for nm, lab, endname, cname, val, zeros, facs in bad:
        if abs(val.imag) > 1e-25 or val.real <= 0 or any(zz < 1 - 1e-9 for zz in zeros):
            genuine.append((nm, lab, endname, cname))
        elif any(to_c(f) is None and f not in (z - 1, z + 1) for f in facs):
            genuine.append((nm, lab, endname, cname))
    print('genuine failures:', genuine)
    return bool(genuine)


def run_trace():
    v6 = -z**-6                                    # direction π − 6θ
    W0 = ['s0', 's1', 'B', 's0', 'B', 's1', 's0', 'B', 's1', 's0', 's1', 'B']
    W1 = ['s0', 's1', 'B', 's0', 'B', 's1', 's0', 's1', 'B']
    hi1 = sp.cancel(S(2) / S(6))
    hi0 = sp.cancel(hi1 * (2 * C(2) - 1))
    ok, res = True, {}
    J1 = sp.cancel(4 * S(1)**2 / ((2 * C(2) + 1) * (2 * C(2) - 1)))
    for nm, W, (a, b), shift in [('W0', W0, (0, hi0), J1), ('W1', W1, (hi0, hi1), -hi0)]:
        out, p, v = trace(W, u, v6)
        good = sp.cancel(v - v6) == 0 and sp.cancel(p - u - shift) == 0
        ok &= good
        print(nm, 'returns in direction S6 with the predicted shift:', good)
        res[nm] = (out, a, b)
    chk = sp.cancel(sp.cancel(J1 / hi1) - 4 * S(1)**2)
    print('rotation fraction |J1|/|J| == 4 sin^2 θ:', chk == 0)
    return ok and chk == 0, res


if __name__ == '__main__':
    import math
    ok_trace, res = run_trace()

    c = sp.symbols('c')
    CLO = sp.Rational(9749, 10000)          # < cos(π/14) = 0.974928 ; the arc 0 < θ < π/14 is c in (cos π/14, 1)
    cache = {}


    def to_c(f):
        """f(z) palindromic or anti-palindromic of degree 2d (after removing z powers): return (polynomial in c, unit) with f/z^d = unit*g(c)."""
        P = sp.Poly(f, z)
        d2 = P.degree() - min(m[0] for m in P.monoms())
        P = sp.Poly(sp.cancel(f / z**min(m[0] for m in P.monoms())), z)
        coeffs = P.all_coeffs()[::-1]
        n = len(coeffs) - 1
        if n % 2:
            return None
        d = n // 2
        pal = all(coeffs[k] == coeffs[n - k] for k in range(n + 1))
        apal = all(coeffs[k] == -coeffs[n - k] for k in range(n + 1))
        if pal:
            g = coeffs[d] + sum(coeffs[d + k] * 2 * sp.chebyshevt(k, c) for k in range(1, d + 1))
            return sp.expand(g), 'real'
        if apal:   # f/z^d = sum a_k (z^k - z^-k) = 2i sum a_k sin kθ = 2i sinθ * sum a_k U_{k-1}(c)
            g = sum(coeffs[d + k] * 2 * sp.chebyshevu(k - 1, c) for k in range(1, d + 1))
            return sp.expand(g), 'i*sin'
        return None


    def arc_zeros(f):
        key = sp.srepr(f)
        if key in cache:
            return cache[key]
        r = to_c(f)
        if r is None:
            out = ('NOT (anti)palindromic', None)
        else:
            g, unit = r
            if sp.Poly(g, c).degree() < 1:
                out = (unit, [])
            else:
                roots = [rt for rt in sp.Poly(g, c).real_roots() if rt > CLO and rt < 1]
                out = (unit, [float(sp.acos(rt) / sp.pi * 14) for rt in roots])   # in units of π/14
        cache[key] = out
        return out


    def classify(expr):
        """factor; return (zero?, sign at θ = π/28, list of (factor, unit, arc zeros))."""
        expr = sp.cancel(expr)
        if expr == 0:
            return 'ZERO', None, []
        num, den = sp.fraction(sp.factor(expr))
        facs = []
        for part in (num, den):
            for f, e in sp.factor_list(part)[1]:
                if f.free_symbols:
                    facs.append((f, e) + arc_zeros(f))
        val = complex(expr.subs(z, sp.exp(sp.I * sp.pi / 28)).evalf(30))
        return 'NZ', val, facs


    bad, rows = [], []
    for nm, (out, a, b) in res.items():
        for lab, s, t in out:
            for endname, uu in (('lo', a), ('hi', b)):
                for cname, ex in (('s', s), ('1-s', 1 - s), ('t', t)):
                    e = sp.cancel(sp.sympify(ex).subs(u, uu))
                    kind, val, facs = classify(e)
                    zeros = sorted({round(zz, 6) for f in facs for zz in (f[3] or [])})
                    rows.append((nm, lab, endname, cname, kind, val, facs))
                    if kind == 'ZERO':
                        continue
                    if abs(val.imag) > 1e-20 or val.real <= 0 or any(zz < 1 - 1e-9 for zz in zeros) or any(f[2] == 'NOT (anti)palindromic' for f in facs):
                        bad.append((nm, lab, endname, cname, val, zeros, [f[0] for f in facs]))
    nz = [r for r in rows if r[4] == 'ZERO']
    print(len(rows), 'conditions;', len(nz), 'identically zero (pinned):', [(r[0], r[1], r[2], r[3]) for r in nz])
    print('conditions failing (non-real, <= 0 at π/28, or a factor zero inside the open arc):', len(bad))
    for b_ in bad: print('   BAD', b_)
    edge = [(r[0], r[1], r[2], r[3]) for r in rows if r[4] != 'ZERO' and any(abs(zz - 1) < 1e-9 for f in r[6] for zz in (f[3] or []))]
    print('conditions vanishing exactly at θ = π/14:', edge)
    allf = {}
    for r in rows:
        for f in r[6]:
            allf[sp.srepr(f[0])] = (f[0], f[2], f[3])
    print(len(allf), 'distinct irreducible factors:')
    for f, unit, zs in allf.values():
        g = to_c(f)
        print(f"   {str(sp.factor(f)):55s} unit={unit:7s} arc zeros (×π/14)={zs}   c-form: {sp.factor(g[0]) if g else None}")

    nonreal = sum(1 for r in rows if r[4] != 'ZERO' and abs(r[5].imag) > 1e-25)
    print('ALL_OK' if ok_trace and not bad_real(bad) and nonreal == 0 else 'FAIL')
