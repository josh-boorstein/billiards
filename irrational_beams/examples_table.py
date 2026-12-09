"""[Deposit] Table 1: the members of the three families, their roots, the minimal polynomials of sigma and the inner fan ends. Paper:
"Irrational right triangles with finitely many perpendicular beams". Research name: probes/s1082_examples_table.py, copied
verbatim except imports (deposit names), paths (data/ and figs/ under irrational_beams/) and this paragraph. Run through
run_all.py.

s1082 — referee A R20 on the Theorem A note: the table of example roots (Table 2 of tex/beamA).

For a few members of Theorem A (F), (ST) and Prop W: alpha/pi (10 digits here, 8 in the note), the minimal polynomial of sigma = 4cos^2(alpha)
(EXACT: the defining equation divided by sin(alpha) (F, W) or sin^2(alpha) (ST) is a polynomial in sigma; sympy factors it and
the factor vanishing at the float root is kept), and the fan ends (F: b_i; ST: eta_i; W: 0, B - 1, 1 with B = 2cot(alpha)sin(eps)).
CONTROLS (asserted): each minimal polynomial agrees with the certified census record (irrational_beams/data/census_exact_all.json)
wherever the census has the angle; (F) J = 1 at m = 2 gives sigma = 1 + sqrt 2; b_J = 1 and eta_j = 0 at the roots.
Not pre-registered: a table of exact values. PRIOR ART: probes/s1082_census_members.py (membership), App A (the W cubic at m = 3).
DATA: none. Output: data/s1082_examples_table.json; prints LaTeX rows.
Run: .venv/bin/python3.13 probes/s1082_examples_table.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
import math
from pathlib import Path

import sympy as sp
from scipy.optimize import brentq

REC = Path("data/census_exact_all.json")
OUT = Path("data/examples_table.json")
k, S = sp.symbols("k S")


def U(n):
    return sp.chebyshevu(n, k) if n >= 0 else sp.Integer(0)


def in_sigma(expr):
    """expr: polynomial in k = cos(alpha), even or odd; return polynomial in S = 4k^2 (odd: divide by k first)."""
    p = sp.Poly(sp.expand(expr), k)
    if all(d % 2 == 0 for (d,) in p.monoms()):
        q = sp.expand(expr)
    else:
        assert all(d % 2 == 1 for (d,) in p.monoms())
        q = sp.expand(expr / k)
    return sp.Poly(sp.expand(q.subs(k, sp.sqrt(S) / 2)), S)


def minpoly_at(P, sigma):
    best = None
    for f, _ in sp.factor_list(P.as_expr())[1]:
        v = abs(float(f.subs(S, sigma)))
        if best is None or v < best[0]:
            best = (v, sp.Poly(f, S))
    f = best[1]
    c = [int(x) for x in f.all_coeffs()]
    if c[0] < 0:
        c = [-x for x in c]
    return c


def F(m, J, a):
    return (-1) ** J * math.cos(a) * math.sin((2 * J + 1) * m * a) - math.sin((m - 1) * a)


def ST(m, j, a):
    return 2 * math.cos(a) * math.sin(j * a) * math.sin((2 * m - j + 1) * a) + math.sin(a) ** 2 - 2 * math.sin(j * a) ** 2


def W(m, a):
    return (math.sin((2 * m + 1) * a) + 3 * math.sin((2 * m - 1) * a) + 2 * math.sin((2 * m - 3) * a)
            - 2 * math.sin(a) - 3 * math.sin(3 * a))


def main():
    census = {}
    for r in json.load(open(REC)):
        if r["CERTIFIED"] and r["irrational"]:
            census.setdefault(round(r["x"], 9), r)
    rows = []
    for m, J in [(2, 1), (2, 2), (2, 3), (3, 2), (4, 3)]:
        P = math.pi / (2 * m)
        a = brentq(lambda a: F(m, J, a), P - P / (2 * m * J + 1) + 1e-13, P - 1e-13)
        e = math.pi - 2 * m * a
        b = [2 / math.tan(a) * sum(math.sin(l * e) for l in range(1, i + 1)) for i in range(J + 1)]
        assert abs(b[J] - 1) < 1e-9
        mu = (2 * J + 1) * m
        E = in_sigma((-1) ** J * k * U(mu - 1) - U(m - 2))         # (F) / sin(alpha)
        rows.append(("F", m, J, a, E, b))
    for m, j in [(3, 2), (5, 3)]:
        a = brentq(lambda a: ST(m, j, a), math.pi / (2 * m + 1) + 1e-13, math.pi / (2 * m) - 1e-13)
        e = math.pi - 2 * m * a
        eta = [1 - 2 / math.sin(a) ** 2 * (math.sin(i * a) ** 2 - math.cos(a) * math.sin(i * a) * math.sin(e + (i - 1) * a))
               for i in range(j + 1)]
        assert abs(eta[j]) < 1e-9
        E = in_sigma(1 - 2 * U(j - 1) ** 2 + 2 * k * U(j - 1) * U(2 * m - j))   # Theta_j / sin^2(alpha)
        rows.append(("ST", m, j, a, E, eta[::-1]))
    for m in (3, 4):
        a = brentq(lambda a: W(m, a), math.pi / (2 * m + 1) + 1e-13, math.pi / (2 * m) - 1e-13)
        e = math.pi - 2 * m * a
        B = 2 / math.tan(a) * math.sin(e)
        E = in_sigma(U(2 * m) + 3 * U(2 * m - 2) + 2 * U(2 * m - 4) - 2 - 3 * U(2))   # (W) / sin(alpha)
        rows.append(("W", m, None, a, E, [0.0, B - 1, 1.0]))
    out = []
    for fam, m, J, a, E, ends in rows:
        sigma = 4 * math.cos(a) ** 2
        c = minpoly_at(E, sigma)
        assert abs(sum(ci * sigma ** (len(c) - 1 - i) for i, ci in enumerate(c))) < 1e-6 * max(map(abs, c)) * sigma ** len(c)
        r = census.get(round(2 * a / math.pi, 9))
        if r is not None:
            cc = [int(x) for x in r["minpoly"]]
            assert cc == c or cc == [-x for x in c], (fam, m, J, c, cc)
        if (fam, m, J) == ("F", 2, 1):
            assert c == [1, -2, -1], c                              # sigma = 1 + sqrt 2
        out.append({"family": fam, "m": m, "J": J, "alpha_over_pi": round(a / math.pi, 10), "minpoly": c,
                    "degree": len(c) - 1, "ends": [round(x, 4) for x in ends], "in_census": r is not None})
    json.dump(out, open(OUT, "w"), indent=1)
    for o in out:
        print(o)


if __name__ == "__main__":
    main()
