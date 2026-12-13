"""[Deposit] Helper of h5_check.py: an independent limit calculus in Fractions (the audit of the over-step lift). Paper: "Non-degenerate finite
points of a limit map lift to irrational right triangles with finitely many perpendicular beams" (in preparation). Research name:
data/scratch/s1104/audit/limcalc.py (audit code of the research repository), copied verbatim except this paragraph.

Independent exact re-check (audit of s1104 over-step lift). Limit calculus of beamcorr def:calc, Fractions only.
State (k1, k2, p), p = a*s + b affine in the launch s; step: g = sgn p, k1' = -k1 + g, k2' = -k2 - 2 g delta with
t' = -p + k1' e + k2' in (-1, 1); p' = -p + 2(k1' e + k2'); close at first hit with k1 = k2 = 0.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import sys
from fractions import Fraction as F
from math import floor, ceil

CAP = 400


def cells_at(e, cap=CAP):
    out, opened = [], F(0)
    stack = [(F(0), F(1), 0, 0, 1, F(0), ())]  # lo, hi, k1, k2, a, b, steps
    while stack:
        lo, hi, k1, k2, a, b, steps = stack.pop()
        if steps and k1 == 0 and k2 == 0:
            out.append((lo, hi, steps)); continue
        if len(steps) >= cap:
            opened += hi - lo; continue
        s0 = -b / a
        if lo < s0 < hi:
            stack.append((lo, s0, k1, k2, a, b, steps)); stack.append((s0, hi, k1, k2, a, b, steps)); continue
        mid = (lo + hi) / 2
        pm = a * mid + b
        g = 1 if pm > 0 else -1
        k1n = -k1 + g
        # u(s) = -(a s + b) + k1n e - k2 ; split where u is an odd integer
        u = lambda s: -(a * s + b) + k1n * e - k2
        ulo, uhi = sorted((u(lo), u(hi)))
        cuts = []
        o = ceil(ulo)
        while o <= uhi:
            if o % 2 == 1 and ulo < o < uhi:
                cuts.append(-(o + b - k1n * e + k2) / a)  # solve -(a s+b)+k1n e-k2 = o
            o += 1
        pts = sorted(set([lo, hi] + [c for c in cuts if lo < c < hi]))
        for x, y in zip(pts, pts[1:]):
            um = u((x + y) / 2)
            E = 2 * floor((um + 1) / 2)  # nearest even integer, |um - E| < 1
            assert abs(um - E) < 1
            d = g * E // 2
            assert 2 * g * d == E
            k2n = -k2 - E
            # p' = -p + 2(k1n e + k2n) : a' = -a, b' = -b + 2(k1n e + k2n)
            stack.append((x, y, k1n, k2n, -a, -b + 2 * (k1n * e + k2n), steps + ((g, d),)))
    # merge adjacent same itinerary
    out.sort()
    merged = []
    for lo, hi, st in out:
        if merged and merged[-1][1] == lo and merged[-1][2] == st:
            merged[-1] = (merged[-1][0], hi, st)
        else:
            merged.append((lo, hi, st))
    return merged, opened


def lines(steps):
    """Per hit nu: k1, k2 and P_nu = (ce, c0) with p_nu = (-1)^nu s + ce*e + c0."""
    k1, k2, P = 0, 0, (0, 0)
    rows = [(0, 0, P)]
    for g, d in steps:
        k1n = -k1 + g; k2n = -k2 - 2 * g * d
        P = (-P[0] + 2 * k1n, -P[1] + 2 * k2n)
        rows.append((k1n, k2n, P)); k1, k2 = k1n, k2n
    return rows


def constraints(steps, e):
    """List of (name, A, B) for constraint value A*s + B > 0 at parameter e."""
    rows = lines(steps)
    pv = lambda nu: ((-1) ** nu, rows[nu][2][0] * e + rows[nu][2][1])
    cs = [('leg s>0', F(1), F(0)), ('leg s<1', F(-1), F(1))]
    for nu in range(1, len(steps) + 1):
        g = steps[nu - 1][0]
        A, B = pv(nu - 1)
        cs.append(('O p%d' % (nu - 1), g * A, g * B))
        A1, B1 = pv(nu)
        tA, tB = F(A1 - A, 2), (B1 - B) / 2
        cs.append(('A t%d<1' % nu, -tA, 1 - tB))
        cs.append(('A t%d>-1' % nu, tA, 1 + tB))
    return cs


def tight(steps, e, s):
    return [n for n, A, B in constraints(steps, e) if A * s + B == 0]


def check_positive_inside(steps, e, lo, hi):
    mid = (lo + hi) / 2
    return all(A * mid + B > 0 for n, A, B in constraints(steps, e))


def zero_line(steps, name):
    """zero line of a named constraint as s = ce*e + c0 (independent of e* )."""
    rows = lines(steps)
    if name.startswith('O p'):
        i = int(name[3:])
        ce, c0 = rows[i][2]
        sg = (-1) ** i
        return (-sg * ce, -sg * c0)  # p_i = sg s + ce e + c0 = 0
    if name.startswith('A t'):
        h = int(name[3:].split('<')[0].split('>')[0])
        om = 1 if '<1' in name else -1
        dce = F(rows[h][2][0] - rows[h - 1][2][0], 2); dc0 = F(rows[h][2][1] - rows[h - 1][2][1], 2)
        sg = (-1) ** h
        return (-sg * dce, sg * (om - dc0))  # t_h = sg s + dce e + dc0 = om
    if name == 'leg s>0':
        return (0, 0)
    if name == 'leg s<1':
        return (0, 1)
    raise ValueError(name)


def second_order(steps, e, Aname, Oname):
    """e2 = -gamma2/gamma' for the pair (A-graze Aname, O-graze Oname)."""
    rows = lines(steps)
    f = lambda x: x * (x * x + 2) / 3
    P2 = [F(0)]
    for nu in range(1, len(steps) + 1):
        x = rows[nu][0] * e + rows[nu][1]
        P2.append(-P2[-1] - f(x))
    h = int(Aname[3:].split('<')[0].split('>')[0]); om = 1 if '<1' in Aname else -1
    xh = rows[h][0] * e + rows[h][1]
    sA2 = (-1) ** h * (-om * xh * xh / 2 - (P2[h] - P2[h - 1]) / 2)
    if Oname == 'leg s>0':
        sO2 = F(0)
    else:
        i = int(Oname[3:]); sO2 = -(-1) ** i * P2[i]
    zA, zO = zero_line(steps, Aname), zero_line(steps, Oname)
    gp = zA[0] - zO[0]
    g0 = zA[0] * e + zA[1] - zO[0] * e - zO[1]
    return g0, gp, -(sA2 - sO2) / gp
