"""[Deposit] *Check* of the hand proof of Lemma 4.2 (the root of (F) is an irrational multiple of pi): closed forms, the symmetry, the
denominator bound, the signs, and a control. Paper: "Irrational right triangles with finitely many perpendicular beams". Research
name: probes/s1082_firr_hand.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under irrational_beams/)
and this paragraph. Run through run_all.py.

s1082 (queue s1081-b, referee B10): checks for the HAND proof that Theorem A(F)'s root is an irrational multiple of pi.

The proof (note tex/beamA lem:Firr; general_triangles.md §s1082):
  Psi(X) := 2 cos X * S_J(pi - 2mX) - sin X,  S_J(y) := sum_{l=1}^J sin(l y);  Psi(alpha) = sin(alpha) (b_J - 1).
  (i)  alpha/pi = a/q in lowest terms in the window 0 < eps = pi - 2m alpha < pi/(2mJ+1)  =>  q >= 2m(J+1) + 1
       (r := q - 2ma >= 1, r(2mJ+1) < q gives a > Jr).
  (ii) Psi(X) = R(e^{iX})/(2i), R in Z[u, 1/u]; e^{i alpha} is a primitive N-th root (N = 2q or q), so Psi vanishes at every
       primitive N-th root; pi/q (N = 2q) or pi - pi/q (N = q odd) is one, and Psi(pi - X) = Psi(X)  =>  Psi(pi/q) = 0.
  (iii) on 0 < X < pi/(2m(J+1)), v := 2mX: S_J(pi - v) = -cos((J+1)v/2) sin(Jv/2)/cos(v/2) < 0 (J even) => Psi < 0;
        S_J(pi - v) = sin((J+1)v/2) cos(Jv/2)/cos(v/2) >= v/pi (J odd) => Psi >= cos X (4mX/pi - tan X) > 0.
This script checks (a) the closed forms symbolically, (b) Psi(pi - X) = Psi(X) symbolically, (c) the bound (i) by enumerating the
window's rationals (and that it is attained), (d) the signs (iii) in interval arithmetic on a grid, (e) a CONTROL: a hypothetical
weaker bound q >= 2mJ + 2 leaves conjugates pi/q at which Psi changes sign -- fires at every EVEN J and no odd J (audit C1);
(the s975b bound Q >= 2mJ+2 is on the ORDER of e^{i alpha}, i.e. q >= mJ+1 only -- weaker still, audit C3).
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
from fractions import Fraction
import sympy as sp
from mpmath import iv, mp

mp.dps = 30
OUT = "data/firr_hand.json"


def closed_forms(Jmax=12):
    v, X, m = sp.symbols("v X m", real=True)
    for J in range(1, Jmax + 1):
        lhs = sum(sp.sin(l * (sp.pi - v)) for l in range(1, J + 1))
        rhs = (-sp.cos((J + 1) * v / 2) * sp.sin(J * v / 2) if J % 2 == 0
               else sp.sin((J + 1) * v / 2) * sp.cos(J * v / 2)) / sp.cos(v / 2)
        assert sp.simplify(sp.expand_trig(sp.expand(lhs - rhs)).rewrite(sp.exp)) == 0, J
        for mm in range(2, 6):
            Psi = lambda Y: 2 * sp.cos(Y) * sum(sp.sin(l * (sp.pi - 2 * mm * Y)) for l in range(1, J + 1)) - sp.sin(Y)
            assert sp.simplify((Psi(sp.pi - X) - Psi(X)).rewrite(sp.exp)) == 0, (J, mm)
    return Jmax


def denominator_bound(Mmax=12, Jmax=12):
    rows = []
    for m in range(2, Mmax + 1):
        for J in range(1, Jmax + 1):
            lo, hi = Fraction(J, 2 * m * J + 1), Fraction(1, 2 * m)   # alpha/pi window (eps > 0, eps < pi/(2mJ+1))
            qmin = None
            for q in range(1, 2 * m * (J + 1) + 2 * m + 2):
                for a in range(1, q):
                    if lo < Fraction(a, q) < hi and Fraction(a, q).denominator == q:
                        qmin = q if qmin is None else min(qmin, q)
                if qmin is not None:
                    break
            assert qmin == 2 * m * (J + 1) + 1, (m, J, qmin)
            rows.append((m, J, qmin))
    return rows


def S_iv(J, y):
    return sum(iv.sin(l * y) for l in range(1, J + 1))


def signs(Mmax=12, Jmax=16, floor=1e-8):
    """Interval check of the sign on [floor * X0, X0], X0 = pi/(2m(J+1)+1) (the largest conjugate pi/q the bound allows),
    by adaptive bisection (Psi(0) = 0, so no cell touches 0)."""
    cells = 0
    for m in range(2, Mmax + 1):
        for J in range(1, Jmax + 1):
            X0 = mp.pi / (2 * m * (J + 1) + 1)
            stack = [(floor * X0, X0)]
            while stack:
                a, b = stack.pop()
                X = iv.mpf([a, b])
                P = 2 * iv.cos(X) * S_iv(J, iv.pi - 2 * m * X) - iv.sin(X)
                cells += 1
                if not ((P.b < 0) if J % 2 == 0 else (P.a > 0)):
                    assert b - a > 1e-12 * X0, (m, J, a, b)
                    c = (a + b) / 2
                    stack += [(a, c), (c, b)]
    return Mmax, Jmax, cells


def control(Mmax=12, Jmax=16):
    """At how many (m, J) does Psi change sign at some pi/q with the OLD bound 2mJ+2 <= q <= 2m(J+1)?"""
    hit = []
    for m in range(2, Mmax + 1):
        for J in range(1, Jmax + 1):
            vals = []
            for q in range(2 * m * J + 2, 2 * m * (J + 1) + 2):
                X = iv.pi / q
                vals.append(2 * iv.cos(X) * S_iv(J, iv.pi - 2 * m * X) - iv.sin(X))
            sgn = {(1 if P.a > 0 else -1 if P.b < 0 else 0) for P in vals}
            if len(sgn) > 1:
                hit.append((m, J))
    return hit


if __name__ == "__main__":
    out = {"closed_forms_Jmax": closed_forms()}
    out["bound_rows"] = len(denominator_bound())
    out["signs_grid"] = signs()
    hit = control()
    out["control_sign_change_old_bound"] = hit
    assert hit, "control did not fire"
    json.dump(out, open(OUT, "w"), indent=1)
    print("closed forms J<=%d ok; bound attained at %d (m,J); signs ok on m<=%d, J<=%d (%d cells); control fires at %d (m,J), e.g. %s"
          % (out["closed_forms_Jmax"], out["bound_rows"], *out["signs_grid"], len(hit), hit[:4]))
