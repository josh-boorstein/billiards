"""[Deposit] Section 7: (H5) at gluing ends with three tight constraints -- the alpha^2 coefficient of the third constraint along the gluing
curve, at 3/16, 1/16 (control: 73/512, 23/512, Appendix A) and 13/32 (-19769/10240 with the (H3) pair, so (H5) fails). Paper:
"Non-degenerate finite points of a limit map lift to irrational right triangles with finitely many perpendicular beams" (in
preparation). Research name: data/scratch/s1104/audit/h5_check.py (audit code of the research repository), copied verbatim except
its sys.path line (removed) and this paragraph. Prints only. Run through run_all.py.

(H5) at multi-tight gluing ends: alpha^2 coefficient, along the gluing curve e = e* + e2 alpha^2, of each extra tight
constraint at the end s(e, alpha) = zero of the designated O-graze. Constraints in cleared form (App. B):
O: g_nu p_{nu-1};  A: 2 cos psi_nu -/+ (p_nu - p_{nu-1}).  Expansions: p_nu = (-1)^nu s + P_nu, P_nu = -P_{nu-1} + W(x_nu),
W = 2x - a^2 f(x), f = x(x^2+2)/3, cos psi = 1 - a^2 x^2/2, x_nu = k1 e + k2.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import sys
from fractions import Fraction as F
from limcalc import cells_at, tight, lines, second_order

f = lambda x: x * (x * x + 2) / 3


def expansions(steps, e):
    """P_nu as (P0(e*), dP0/de, P2(e*)) ; x_nu(e*) ; dx/de = k1."""
    rows = lines(steps)
    P0, D, P2 = [F(0)], [F(0)], [F(0)]
    X = [F(0)]
    for nu in range(1, len(steps) + 1):
        k1, k2 = rows[nu][0], rows[nu][1]
        x = k1 * e + k2
        X.append(x)
        P0.append(-P0[-1] + 2 * x); D.append(-D[-1] + 2 * k1); P2.append(-P2[-1] - f(x))
    return P0, D, P2, X, rows


def end_point(steps, e, Oname, e2):
    """s on the curve: (s0, s2) with s = s0 + a^2 s2 (includes e2 drift)."""
    P0, D, P2, X, rows = expansions(steps, e)
    if Oname == 'leg s>0':
        return F(0), F(0)
    i = int(Oname[3:]); sg = (-1) ** i
    return -sg * P0[i], -sg * (P2[i] + D[i] * e2)


def value(steps, e, name, s0, s2, e2):
    P0, D, P2, X, rows = expansions(steps, e)
    p0 = lambda nu: (-1) ** nu * s0 + P0[nu]
    p2 = lambda nu: (-1) ** nu * s2 + P2[nu] + D[nu] * e2
    if name == 'leg s<1':
        return 1 - s0, -s2
    if name.startswith('O p'):
        i = int(name[3:]); g = steps[i][0]
        return g * p0(i), g * p2(i)
    h = int(name[3:].split('<')[0].split('>')[0]); sgn = 1 if '<1' in name else -1
    x = X[h]; k1 = rows[h][0]
    c0, c2 = F(2), -x * x - 2 * x * k1 * e2 * 0  # cos: 1 - a^2 x^2/2 ; x drift is O(a^2) -> enters at a^4
    c2 = -x * x
    return c0 - sgn * (p0(h) - p0(h - 1)), c2 - sgn * (p2(h) - p2(h - 1))


def run(Gs, pair_lo):
    G = F(Gs); e = 2 * G
    cells, _ = cells_at(e)
    print('=====', Gs)
    for i, (lo, hi, st) in enumerate(cells):
        for end, s in (('lo', lo), ('hi', hi)):
            t = set(tight(st, e, s))
            if len(t - {'O p0'}) < 3: continue
            As = sorted(n for n in t if n.startswith('A t')); Os = sorted(n for n in t if n.startswith('O p') and n != 'O p0')
            if 'leg s>0' in t: Os = ['leg s>0'] + Os
            print(' cell', i, end, s, 'tight', sorted(t))
            for A in As:
                for O in Os:
                    g0, gp, e2 = second_order(st, e, A, O)
                    s0, s2 = end_point(st, e, O, e2)
                    assert s0 == s
                    extras = [n for n in t if n not in (A, O, 'O p0', 'leg s>0')]
                    vals = {n: value(st, e, n, s0, s2, e2) for n in extras + [A]}
                    print('   pair', A, O, "gamma'", gp, 'e2', e2, '| on-curve (v0, v2):',
                          {n: (str(v[0]), str(v[1])) for n, v in vals.items()})


for Gs in ['3/16', '1/16', '13/32']:
    run(Gs, None)
