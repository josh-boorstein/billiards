"""[Deposit] Lemma 3.3 (the window defect, exact on every cell with h <= HMAX), Lemma 3.4 (the even continued fraction integral = 1/2, with the
unaccelerated control), Proposition 3.5 and Theorem 4(ii) (c_U from exact sums; the constant c_Z = 0.29301...). Paper: "The limit
map of perpendicular beams in right triangles IV: the staying cells, generated and counted by one Farey tree" (IV, in
preparation). Research name: probes/s1163_ztail_constant.py, copied verbatim except the import of _setup and this paragraph. Run
through run_tree.py.

s1163 keeper: T_G IV Lemma 2.12 (the window defect), Lemma 2.13 (an even continued fraction integral), Prop 2.14
(the constant term of the closing-hit tail on Z).  Ledger: general_triangles.md §s1162c (5)-(9).

Checks (exact unless stated):
  (A) Lemma 2.12 (i)-(iii) on every cell with h <= HMAX: the innermost-letter recursion for (a, b, delta) agrees with the
      cells built by Thm 2.6(iii) (letters prepended); a < b; the pairs are exactly the coprime 0 < a < b, a + b odd,
      a + b <= HMAX (bijection); delta = 1 + a*Upsilon(a/b) with Upsilon computed in exact rationals (sample).
  (B) Lemma 2.13: int_0^1 Upsilon(z) dz/(1+z) = 1/2 (midpoint rule, float, S-runs accelerated).
      CONTROL that fires: the same rule with an 80-step UNaccelerated Upsilon gives ~0.4938 (slow runs near z = 1).
  (C) Prop 2.14 (a): Q*U(Q) - (2/pi^2) log Q -> c_U (exact sums to N = 2e6).
  (D) Prop 2.14: Lam*A_Z(ell > Lam) - (4/pi^2) log Lam at Lam <= HMAX against C (convergence is slow: M*D_M -> 1/pi^2
      from above), and M*D_M itself.
Run: .venv/bin/python3.13 probes/s1163_ztail_constant.py [HMAX]   (~1 min at HMAX = 3000)
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import sys, math
from fractions import Fraction
import numpy as np

HMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
PI2 = math.pi**2


def cells(hmax):
    """All cells inside Z with h <= hmax, by prepending letters to B (IV Thm 2.6(iii) rules): (h0, h1, ell)."""
    out = []
    stack = [((0, 1), (1, 1), 2, 1)]
    while stack:
        (n0, m0), (n1, m1), t, p = stack.pop()
        out.append((n0 + m0, n1 + m1, 2*(t + p - 1)))
        for L in 'SRT':
            if L == 'S':   e0, e1, tp = (n0+m0, m0), (n1+m1, m1), (t, p+t-1)
            elif L == 'R': e0, e1, tp = (n0, 2*n0+m0), (n1, 2*n1+m1), (t+2*p, p)
            else:          e0, e1, tp = (n0+m0, 2*n0+m0), (n1+m1, 2*n1+m1), (t+2*p, t+p)
            if sum(e0) + sum(e1) <= hmax:
                stack.append((e0, e1, tp[0], tp[1]))
    return out


def inner_recursion(hmax):
    """Lemma 2.12(i): (a, b, delta) from (1, 2, 1) by appending innermost letters."""
    out = {}
    stack = [(1, 2, 1)]
    while stack:
        a, b, d = stack.pop()
        out[(a, b)] = d
        for na, nb, nd in ((a, b + 2*a, d), (b, 2*b + a, d), (b, 2*b - a, d + b - a)):
            if na + nb <= hmax:
                stack.append((na, nb, nd))
    return out


def upsilon_exact(z):
    """Upsilon(z) for rational z, by its definition (even CF orbit, Pi_i, minus points), in exact arithmetic."""
    ups, Pi = Fraction(0), Fraction(1)
    while z != 0:
        x = 1/z
        n = 2*math.floor((x + 1)/2)            # even integer with |x - n| < 1 (x never odd here)
        assert abs(x - n) < 1
        znext = abs(x - n)
        if x < n:
            ups += Pi - Pi*znext
        Pi *= znext
        z = znext
    return ups


def upsilon_float(z, accelerate=True, depth=80):
    """Upsilon(z) = (1/a) * sum over S-stages of (b - a) on the real pair (a, b) = (z, 1); S-runs keep c = b - a."""
    a, b, y = z, 1.0, 0.0
    for _ in range(10000 if accelerate else depth):
        if a < 1e-15*z:
            break
        if b > 3*a:
            b -= 2*a*math.floor((b - a)/(2*a))
            if b <= a: b += 2*a
        if b > 2*a:
            a, b = b - 2*a, a
        elif b < 2*a:
            c = b - a
            m = max(1, math.ceil(a/c) - 1) if accelerate else 1
            y += m*c; a = a - m*c; b = a + c
        else:
            break
    return y/z


def main():
    # (A)
    cl = cells(HMAX)
    rec = inner_recursion(HMAX)
    bad = sum(1 for h0, h1, ell in cl if h0 >= h1 or rec.get((h0, h1)) != h0 + h1 - ell//2)
    pairs = {(h0, h1) for h0, h1, _ in cl}
    want = {(a, b) for b in range(2, HMAX) for a in range(1, b) if a + b <= HMAX and (a + b) % 2 and math.gcd(a, b) == 1}
    print("(A) cells %d (h <= %d): recursion/ordering mismatches %d; pair set == coprime a<b, a+b odd: %s (%d vs %d)"
          % (len(cl), HMAX, bad, pairs == want, len(pairs), len(want)))
    rng = np.random.default_rng(0)
    sample = [cl[i] for i in rng.choice(len(cl), 3000, replace=False)]
    bad_u = sum(1 for h0, h1, ell in sample if 1 + h0*upsilon_exact(Fraction(h0, h1)) != h0 + h1 - ell//2)
    print("    delta = 1 + a*Upsilon(a/b), exact rationals, 3000 random cells: mismatches %d" % bad_u)
    # (B)
    N = 400_000
    zs = (np.arange(N) + 0.5)/N
    I = float(np.mean([upsilon_float(z)/(1 + z) for z in zs]))
    Ic = float(np.mean([upsilon_float(z, accelerate=False)/(1 + z) for z in zs[::4]]))
    print("(B) int Upsilon/(1+z) = %.6f (Lemma 2.13: 0.5);  CONTROL unaccelerated 80 steps: %.4f (should miss)" % (I, Ic))
    # (C)
    Nn = 2_000_000
    mu = np.ones(Nn + 1, np.int8); isp = np.ones(Nn + 1, bool); isp[:2] = False
    for q in range(2, int(Nn**0.5) + 1):
        if isp[q]: isp[q*q::q] = False
    for q in np.nonzero(isp)[0]:
        mu[q::q] *= -1; mu[q*q::q*q] = 0
    Hn = np.concatenate([[0.0], np.cumsum(1/np.arange(1, Nn + 1))]); Hs = np.zeros(Nn + 1)
    for d in np.nonzero(mu[1:])[0] + 1:
        if d % 2: Hs[np.arange(d, Nn + 1, 2*d)] += mu[d]/d*Hn[np.arange(d, Nn + 1, 2*d)//d - 1]
    terms = np.zeros(Nn + 1); odd = np.arange(3, Nn + 1, 2); terms[odd] = 0.5*Hs[odd]/odd.astype(float)**2
    cum = np.cumsum(terms[::-1])[::-1]
    zr = -0.5699609930945  # zeta'(2)/zeta(2)
    gam = 0.5772156649015329
    cU = 2/PI2*(1 + gam - zr - math.log(2)/3)
    C = 4/PI2*(0.5 + gam - zr - 4*math.log(2)/3)
    A, B = 4/PI2, 2*(cU - 4/PI2)
    for Q in (10**4, 10**5):
        U = cum[Q + 1] + 0.5*(A*math.log(Nn) + 2*A + B)/Nn
        print("(C) Q=%6d: Q*U(Q) - (2/pi^2) log Q = %.6f   c_U = %.6f" % (Q, Q*U - 2/PI2*math.log(Q), cU))
    # (D)
    R = np.array(cl, dtype=np.int64); h0, h1, ell = R[:, 0], R[:, 1], R[:, 2]; h = h0 + h1
    area = 1/(2.0*h0*h1*h)
    print("(D) total area %.6f (1/4 up to the h > HMAX tail)" % area.sum())
    for Lam in (1000, 2000, HMAX - HMAX % 2):
        if Lam > HMAX: continue
        M = Lam//2
        MD = M*area[(h > M) & (ell <= Lam)].sum()
        U = cum[M + 1] + 0.5*(A*math.log(Nn) + 2*A + B)/Nn
        AZ = U - area[(h > M) & (ell <= Lam)].sum()      # exact: cells with h > M and ell > Lam, all have h <= Lam <= HMAX
        print("    Lam=%5d: M*D_M = %.4f (-> 1/pi^2 = %.4f);  Lam*A_Z - (4/pi^2) log Lam = %.4f (-> C = %.5f)"
              % (Lam, MD, 1/PI2, Lam*AZ - 4/PI2*math.log(Lam), C))


if __name__ == '__main__':
    main()
