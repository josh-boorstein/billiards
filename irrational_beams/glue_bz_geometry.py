"""[Deposit] Remark 6.1 (the group): B^{-1}Z parabolic, the Moebius actions of B and Z, their fixed points, exact (sympy); the hyperbolic
triangle (0, p, 1) with angles (alpha, alpha, 0) in floating point; control: a rotation about the wrong centre is not parabolic.
Paper: "Irrational right triangles with finitely many perpendicular beams: the angle equations of a continued-fraction class are
matrix products" (the gluing note, in preparation). Research name: probes/s1107_bz_geometry.py, copied verbatim except imports
(deposit names), paths (data/ and figs/ under irrational_beams/) and this paragraph. Run through run_glue.py.

s1107 — the two generators of [GLUE-PRODUCT] (§s1106b) as hyperbolic rotations.

B = (z-1)^{-1} [[-(1+3z), -2z(1+z)], [2(1+z), z(z+3)]],  Z = diag(1, z),  z = e^{2i alpha}.

The gluing sum is the row functional (1, w)·V with w = e^{i eps}; V -> M V acts on w by the
Moebius map w' = (M01 + w M11)/(M00 + w M10)  (since (1, w) M = lam(w) (1, w')).

Asserted, EXACT (sympy, symbolic z):
  (1) tr(B^{-1} Z) = -2, det(B^{-1} Z) = 1, B^{-1} Z != -I  ==> B^{-1} Z parabolic at every z.
  (2) Z: w -> z w (rotation by +2 alpha about 0).  B: fixed points p = (1+z)/2, p* = 2z/(1+z);
      p* = 1/conj(p) on |z| = 1 (so, the multiplier being unimodular, B preserves |w| = 1);
      multiplier of B at p is 1/z (rotation by -2 alpha about p); p = cos(alpha) e^{i alpha}.
  (3) parabolic fixed points: B^{-1}Z fixes w = z, Z B^{-1} fixes w = 1.
Asserted, FLOAT (12 digits): the hyperbolic triangle (0, p, 1) has angles (alpha, alpha, 0).
CONTROL (must fire): a rotation by -2 alpha about a point q = r e^{i alpha} with r != cos alpha,
  composed with Z the same way, is NOT parabolic.
Reading (not asserted here): <B, Z> = rotation subgroup of the reflection group of the hyperbolic
  (alpha, alpha, 0) triangle; at alpha = pi/n the (n, n, oo) triangle group.

PRIOR ART: rulings.py --grep q-deform / unfolding group / hecke → none on these generators;
  ledgers: grep q-deform, Morier, Ovsienko, q-integer, Hecke, triangle group → no hit on this object
  (two passing lit-log mentions of q-rationals, audits/s1097_lit_tau.md, s1100_lit_overview.md).
DATA: none (pure algebra).
Run: PYTHONPATH=... .venv/bin/python3.13 probes/s1107_bz_geometry.py   (~2 s)
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import cmath
import math

import sympy as sp

z, w = sp.symbols('z w')
B = sp.Matrix([[-(1 + 3 * z), -2 * z * (1 + z)], [2 * (1 + z), z * (z + 3)]]) / (z - 1)
Z = sp.diag(1, z)


def mob(M):
    r = sp.Matrix([[1, w]]) * M
    return sp.simplify(r[1] / r[0])


def main():
    # (1) parabolic quotient
    Q = sp.simplify(B.inv() * Z)
    assert sp.simplify(Q.trace() + 2) == 0 and sp.simplify(Q.det() - 1) == 0
    assert sp.simplify(Q + sp.eye(2)) != sp.zeros(2)
    assert sp.simplify(B.det() - z) == 0 and sp.simplify(B.trace() - 1 - z) == 0
    # (2) Moebius actions
    mB, mZ = mob(B), mob(Z)
    assert sp.simplify(mZ - z * w) == 0
    p, ps = (1 + z) / 2, 2 * z / (1 + z)
    for f in (p, ps):
        assert sp.simplify(mB.subs(w, f) - f) == 0
    a = sp.symbols('a', real=True)
    zz = sp.exp(2 * sp.I * a)
    assert sp.simplify((ps * (1 + 1 / z) / 2).subs(z, zz) - 1) == 0          # p* = 1/conj(p)
    # fixed points p, 1/conj(p) with a unimodular multiplier => B preserves |w| = 1
    mult = sp.simplify(sp.diff(mB, w).subs(w, p))
    assert sp.simplify(mult - 1 / z) == 0
    assert sp.simplify((p.subs(z, zz) - sp.cos(a) * sp.exp(sp.I * a)).rewrite(sp.exp)) == 0  # p = cos(a) e^{ia}
    # (3) parabolic fixed points
    assert sp.simplify(mob(B.inv() * Z).subs(w, z) - z) == 0
    assert sp.simplify(mob(Z * B.inv()).subs(w, 1) - 1) == 0

    # float: hyperbolic angles of (0, p, 1)
    def tangent(P, Qp):
        t = (Qp - P) / (1 - P.conjugate() * Qp)
        return t / abs(t)

    def rot_about(c, theta):           # hyperbolic rotation of the disk by theta about c
        e = cmath.exp(1j * theta)
        T = lambda x: (x - c) / (1 - c.conjugate() * x)
        Ti = lambda y: (y + c) / (1 + c.conjugate() * y)
        return lambda x: Ti(e * T(x))

    def is_parabolic(F):               # Moebius trace^2/det from three-point fit
        pts = [0.3 + 0.1j, -0.2 + 0.4j, 0.1 - 0.5j]
        # solve F(x) = (A x + Bc)/(C x + D) via cross-ratio-free linear system
        import numpy as np
        rows, rhs = [], []
        for x in pts:
            y = F(x)
            rows.append([x, 1, -x * y]); rhs.append(y)   # D normalised to 1
        A_, B_, C_ = np.linalg.solve(np.array(rows), np.array(rhs))
        tr, det = A_ + 1, A_ - B_ * C_
        return abs(tr * tr / det - 4) < 1e-9

    for al in (0.1, 0.3, 0.7, 1.2):
        pc = math.cos(al) * cmath.exp(1j * al)
        a0 = abs(cmath.phase(tangent(0j, pc) / tangent(0j, 1 + 0j)))
        ap = abs(cmath.phase(tangent(pc, 0j) / tangent(pc, 1 + 0j)))
        assert abs(a0 - al) < 1e-12 and abs(ap - al) < 1e-12
        Zf = rot_about(0j, 2 * al)
        Binv = rot_about(pc, 2 * al)    # B^{-1}: +2 alpha about p
        assert is_parabolic(lambda x: Binv(Zf(x)))
        # CONTROL: wrong centre radius
        for r in (0.8 * math.cos(al), min(0.99, 1.1 * math.cos(al))):
            qc = r * cmath.exp(1j * al)
            assert not is_parabolic(lambda x: rot_about(qc, 2 * al)(Zf(x)))
    print("s1107_bz_geometry: all asserts passed (exact (1)-(3); angles (a,a,0); control fires)")


if __name__ == "__main__":
    main()
