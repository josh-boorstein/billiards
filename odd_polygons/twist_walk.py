"""[Deposit] helper: the floating-point twist walker of trapezoids. Paper: "Non-periodic perpendicular billiards in rational polygons of every odd denominator N >= 15". Research name: probes/s931_twist_walk.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under odd_polygons/) and this paragraph. Run through run_all.py; the usage lines below are the research repo's. Bracketed IDs and section marks (§sNNN) refer to the project's internal ledgers.

Helper module (no docstring in the research file).
"""
# s931 (moved from scratch for `s931-b`): the TWIST-TORUS model of the t -> 0 end of the parallel-cut trapezoid families (rescaled by 1/t: caps fixed,
# strip height h = sin(a1*pi/N)·(leg1=1)), strip transit in direction theta jumps analytically with a VIRTUAL strip length
# per |tan theta| class: shift = D_k * tan(theta) folded into [0, h].  Float (double) survey only.
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = odd_polygons/)
import math, random, sys, json, collections

N = 7


def setup(a, b_leg3, alpha, N_=None):
    global N
    if N_ is not None:
        N = N_
    """a = angles (trapezoid a0+a3 = a1+a2 = N); legs: side1 length 1, side3 length b_leg3 (rescaled); alpha = dict k -> twist in [0,1)"""
    pi = math.pi
    A0, A1 = a[0] * pi / N, a[1] * pi / N
    h = math.sin(A1)
    xL = b_leg3 * math.cos(A0)
    assert abs(b_leg3 * math.sin(A0) - h) < 1e-12
    BIG = 1000.0       # nominal base length; the strip length only enters through the twists
    V = [(0.0, 0.0), (BIG, 0.0), (BIG + math.cos(pi - A1), h), (xL, h)]
    xR = V[2][0]
    return dict(V=V, h=h, xL=xL, xR=xR, alpha=alpha, a=a)


def seg_hit(P, u, A, B):
    ex, ey = B[0] - A[0], B[1] - A[1]
    den = u[0] * ey - u[1] * ex
    if abs(den) < 1e-15:
        return None
    wx, wy = A[0] - P[0], A[1] - P[1]
    tt = (wx * ey - wy * ex) / den
    s = (wx * u[1] - wy * u[0]) / den
    return tt, s


def walk(M, start_vertex, d, cap=400, eps=1e-11):
    """d = direction index mod 4N (unit pi/(2N)); returns ('perp', side, steps, transits) / ('vertex', v, ...) / ('cap',...)"""
    V, h, xL, xR = M['V'], M['h'], M['xL'], M['xR']
    m = [0, None, 0, None]
    idx = [0]
    for j in range(1, 4):
        idx.append(idx[-1] + 2 * (N - M['a'][j]))
    idx = [x % (4 * N) for x in idx]
    m = [x % (2 * N) for x in idx]
    P = V[start_vertex]
    skip = start_vertex
    transits = 0
    for step in range(cap):
        th = math.pi * d / (2 * N)
        u = (math.cos(th), math.sin(th))
        # strip jump: if inside strip x-range (strictly) and moving horizontally, jump to the other end
        if xL + eps < P[0] < xR - eps and abs(u[0]) > 1e-9 and 0 <= P[1] <= h:
            pass
        best = None
        for j in range(4):
            r = seg_hit(P, u, V[j], V[(j + 1) % 4])
            if r is None:
                continue
            tt, s = r
            if tt <= 1e-12 or s < -1e-12 or s > 1 + 1e-12:
                continue
            if best is None or tt < best[0]:
                best = (tt, j, s)
        if best is None:
            return ('err', None, step, transits)     # numerically at a vertex (float); count separately
        tt, j, s = best
        X = (P[0] + tt * u[0], P[1] + tt * u[1])
        # does the segment P->X cross into the strip interior? if it crosses x = xL going right or x = xR going left, jump
        if u[0] > 1e-9 and P[0] < xL - 1e-12 and X[0] > xL + 1e-12 or (u[0] > 1e-9 and abs(P[0] - xL) <= 1e-12 and X[0] > xL + 1e-12):
            y0 = P[1] + (xL - P[0]) * u[1] / u[0]
            X, d, P = jump(M, (xL, y0), d, +1)
            transits += 1
            continue
        if u[0] < -1e-9 and P[0] > xR + 1e-12 and X[0] < xR - 1e-12 or (u[0] < -1e-9 and abs(P[0] - xR) <= 1e-12 and X[0] < xR - 1e-12):
            y0 = P[1] + (xR - P[0]) * u[1] / u[0]
            X, d, P = jump(M, (xR, y0), d, -1)
            transits += 1
            continue
        if s < eps:
            return ('vertex', j, step, transits)
        if s > 1 - eps:
            return ('vertex', (j + 1) % 4, step, transits)
        if (d - m[j] - N) % (2 * N) == 0:
            return ('perp', j, step, transits)
        d = (2 * m[j] - d) % (4 * N)
        P = X
    return ('cap', None, cap, transits)


def jump(M, Q, d, sgn):
    """enter the strip at Q (x = xL going right, or x = xR going left); exit at the other end"""
    h = M['h']
    th = math.pi * d / (2 * N)
    k = round(abs(math.atan(math.tan(th))) / (math.pi / (2 * N)))     # odd k in 1,3,5
    tk = math.tan(k * math.pi / (2 * N))
    shift_total = M['alpha'][k] * 2 * h      # D_k * tan(theta_k) mod 2h, as the twist
    up = math.sin(th) > 0
    Y = Q[1] + (shift_total if up else -shift_total)
    Y %= 2 * h
    if Y <= h:
        y, upn = Y, up
    else:
        y, upn = 2 * h - Y, not up
    # new direction: same |angle|, vertical sense upn
    dirs = [x for x in range(4 * N) if abs(math.cos(math.pi * x / (2 * N)) - math.cos(th)) < 1e-12 and (math.sin(math.pi * x / (2 * N)) > 0) == upn]
    dn = dirs[0]
    xe = M['xR'] if sgn > 0 else M['xL']
    return None, dn, (xe, y)
