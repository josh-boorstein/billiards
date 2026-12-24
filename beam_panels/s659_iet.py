"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s659_iet.py, copied verbatim except this paragraph and, if it had one, its research sys.path line (replaced
by the import of _setup). A library: it is imported by the TGT scripts, not run.

s659 — the fan model as an explicit quasi-periodic infinite IET (queue `s656-a`, §185 (12)).

State before fan k: (m, u), m = half-turn level, u = ρ sin α ∈ (−1, 1). One fan:
    m' = m + sign u ;  M = round(m'/x − arcsin(u)/(πx)) ;  g = π(xM − m') ;  u' = u + 2 cos α sin g
(the closed form of fan_sweep's scan, §185 (12) (I5); S := 2m − u makes it a Lebesgue-preserving piecewise
translation of ℝ). `orbit(m0, u0, x, cap)` runs until the state returns to (m0, u0) (|Δu| < 1e-9) and
returns (period, m_min, m_max, window width in u) — any start, not only the leg.
"""
import math
import sys

import numpy as np
from numba import njit

PI = math.pi


@njit(cache=True)
def orbit(m0, u0, x, cap):
    al = x * PI / 2
    ca = math.cos(al)
    m, u = m0, u0
    lo, hi = -1.0, 1.0           # window for u0, intersected over the orbit (u_k = u0 + (u_k − u0))
    mmin, mmax = m0, m0
    for k in range(cap):
        sg = 1 if u > 0 else -1
        d = u - u0
        if sg > 0:
            lo = max(lo, -d)
        else:
            hi = min(hi, -d)
        m = m + sg
        t = m / x - math.asin(u) / (PI * x)
        M = round(t)
        g = PI * (x * M - m)
        # piece I_g = (−sin(g+α), sin(α−g)) ∩ (−1,1)
        a, b = -math.sin(g + al), math.sin(al - g)
        lo = max(lo, a - d); hi = min(hi, b - d)
        u = u + 2 * ca * math.sin(g)
        if m < mmin:
            mmin = m
        if m > mmax:
            mmax = m
        if m == m0 and abs(u - u0) < 1e-9:
            return k + 1, mmin, mmax, hi - lo
    return -1, mmin, mmax, hi - lo


if __name__ == '__main__':
    import json
    import _setup  # noqa: F401,E402  (deposit: replaces the research sys.path line)
    from s659_walk import store_rows, branches
    mode = sys.argv[1] if len(sys.argv) > 1 else 'check'
    rows = store_rows()
    if mode == 'check':
        # leg launches: (0, s sin α) — period should be 2·nf, m_max = round(x·mbar), width = w·sin α
        ok = n = 0
        for row in rows[:5]:
            x = float(row['x']); sa = math.sin(x * PI / 2)
            for lo, hi, nf, mbar, *_ in branches(row)[:40]:
                if nf > 2e6:
                    continue
                N, a, b, W = orbit(0, (lo + hi) / 2 * sa, x, 4 * int(nf) + 10)
                n += 1
                good = N == 2 * nf and b == round(x * mbar) and abs(W / sa - (hi - lo)) < 1e-6 * max(1, (hi - lo) * 1e6)
                ok += good
                if not good and n - ok <= 5:
                    print('  mismatch', x, nf, mbar, hi - lo, '->', N, a, b, W / sa)
        print('leg launches: %d/%d match (period 2nf, m_max, width)' % (ok, n))
    if mode == 'anywhere':
        # random starts at level m0, u0 ~ U(−1,1): period, level range, width — is every cylinder localized?
        import random
        nx = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        per = int(sys.argv[3]) if len(sys.argv) > 3 else 60
        cap = 2 * 10**7
        out = []
        for row in rows[:nx]:
            x = float(row['x'])
            R = random.Random(int(row['seed']))
            for m0 in (0, 50, 1000, 100000):
                res = []
                for _ in range(per):
                    u0 = R.uniform(-1, 1)
                    N, a, b, W = orbit(m0, u0, x, cap)
                    res.append((N, a - m0, b - m0, W))
                    out.append((x, m0, u0, N, a, b, W))
                done = [r for r in res if r[0] > 0]
                spread = np.array([r[2] - r[1] for r in done]); lw = np.array([math.log(1 / r[3]) for r in done])
                print('x %.4f m0 %6d  periodic %d/%d  spread med %4.0f max %4.0f | ln(1/w) med %5.1f | spread/ln(1/w) med %.2f max %.2f | up/down med %+.0f/%+.0f' % (
                    x, m0, len(done), per, np.median(spread), spread.max(), np.median(lw), np.median(spread / lw), (spread / lw).max(),
                    np.median([r[2] for r in done]), np.median([r[1] for r in done])))
        json.dump(out, open('data/s659_anywhere.json', 'w'))


@njit(cache=True)
def ranges(m0, u0, x, Ts):
    """level range (max − min) after each T in Ts (increasing) from (m0, u0)."""
    al = x * PI / 2
    ca = math.cos(al)
    m, u = m0, u0
    mmin, mmax = m0, m0
    out = np.zeros(len(Ts), np.int64)
    j = 0
    for k in range(Ts[-1]):
        sg = 1 if u > 0 else -1
        m = m + sg
        M = round(m / x - math.asin(u) / (PI * x))
        g = PI * (x * M - m)
        u = u + 2 * ca * math.sin(g)
        if m < mmin:
            mmin = m
        if m > mmax:
            mmax = m
        if k + 1 == Ts[j]:
            out[j] = mmax - mmin
            j += 1
    return out


if __name__ == '__main__' and sys.argv[1] == 'range':
    import random
    nx = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    per = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    Ts = np.array([10**3, 10**4, 10**5, 10**6, 10**7], np.int64)
    out = []
    for row in rows[:nx]:
        x = float(row['x']); R = random.Random(7 + int(row['seed']))
        line = []
        for m0 in (50, 1000, 100000, 10**7):
            rs = np.array([ranges(m0, R.uniform(-1, 1), x, Ts) for _ in range(per)])
            out.append(dict(x=x, m0=m0, ranges=rs.tolist()))
            line.append('m0=%-8d %s' % (m0, '/'.join('%d' % v for v in np.median(rs, 0))))
        print('x %.4f  median range at T=1e3..1e7:  %s' % (x, '   '.join(line)))
    json.dump(out, open('data/s659_range.json', 'w'))

if __name__ == '__main__' and sys.argv[1] == 'rational':
    # same range test at convergents p/q of a store x: ℤ-periodic covers (environment period p in m)
    import random
    from fractions import Fraction
    i = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    x = float(rows[i]['x'])
    Ts = np.array([10**3, 10**4, 10**5, 10**6, 10**7], np.int64)
    R = random.Random(3)
    fr = [Fraction(x).limit_denominator(d) for d in (10, 40, 200, 2000, 30000)]
    for xx in sorted(set(fr), key=lambda f: f.denominator) + [x]:
        xv = float(xx)
        rs = np.array([ranges(1000, R.uniform(-1, 1), xv, Ts) for _ in range(16)])
        print('x = %-14s median range at T=1e3..1e7: %s   max at 1e7: %d' % (xx, '/'.join('%d' % v for v in np.median(rs, 0)), rs[:, -1].max()))
