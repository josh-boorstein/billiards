"""[Deposit] Section 6 of I, the last sentence of the census paragraph: above 1/2, at even denominator, the launches of (e - 1, 1) that never
close have total length exactly 2/q (Corollary 4.10 of I) -- "the census agrees at all 144 values of G with q <= 80" (every even q
<= 40, three p each for 42 <= q <= 80); odd q close (216 values). The research file is the independent audit of the theorem behind
Proposition 4.7 of I (nothing above 1/2): its own exact rotation model, checked against tg_class.walk and limit_census.split_fans.
Paper I: "The limit map of perpendicular beams in right triangles I: the integer atlas and the finite points". Research name:
data/scratch/s993/audit/audit_above.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under
tg_limit_map/) and this paragraph. Run through run_all.py.

s993 audit of [TG-ABOVE-EVEN] (general_triangles.md §s987 (2)). Own code: the rotation/cocycle model is built from the STATED
intervals only; probes/s983_tg_class.walk and probes/s979_limit_census.split_fans are used as ground truth only.
Usage: python audit_above.py → data/scratch/s993/audit/audit_above.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import json
import random
import sys
from fractions import Fraction as Fr
from math import gcd

from tg_class import walk
from limit_census import split_fans


def ivs(e):
    return dict(A0=(e - 1, 3 * e - 3), A1=(3 * e - 3, 2 * e - 1), A2=(2 * e - 1, e + 1))


def wrap(x, e):
    lo = e - 1
    while x < lo:
        x += 2
    while x >= lo + 2:
        x -= 2
    return x


def f(x, e):
    I = ivs(e)
    if I['A1'][0] <= x < I['A1'][1]:
        return 1
    if I['A2'][0] <= x < I['A2'][1]:
        return -1
    return 0


def detector(e, s):
    """exact, cap-free: ('close', hit) | ('never', period_sum, min_height). Model as stated: X0 = s, n0 = 0, fold at first X in A2 at n = 0."""
    rho = 4 - 2 * e
    X, n, N = s, 0, 0
    hs, xs = [], []
    while True:
        if n == 0 and f(X, e) == -1:
            return ('close', 2 * N + 2)
        hs.append(n)
        xs.append(X)
        n += f(X, e)
        X = wrap(X + rho, e)
        N += 1
        if X == s:                      # one full period done
            P = N
            S = n
            if S >= 0:
                return ('never', S, min(hs))
            # S < 0: keep going; closes within finitely many periods
        if N > 10 ** 6:
            raise RuntimeError


def walk_states(e, s, cap):
    """replicates walk's update, recording (k1, k2, p) after every hit (for the z_j = p_2j check)."""
    k1, k2, p = 0, 0, s
    out = [(k1, k2, p)]
    for n in range(cap):
        if p == 0:
            return out, 'tie'
        sg = 1 if p > 0 else -1
        k1n = -k1 + sg
        F = -p + k1n * e - k2
        import math
        delta = math.floor(F / (2 * sg) + Fr(1, 2))
        tn = F - 2 * sg * delta
        if abs(tn) >= 1:
            return out, 'tie'
        k2n = -k2 - 2 * sg * delta
        p = -p + 2 * (k1n * e + k2n)
        k1, k2 = k1n, k2n
        out.append((k1, k2, p))
        if k1 == 0 and k2 == 0:
            return out, 'close'
        if k1 not in (0, 1):
            return out, 'climb'
    return out, 'cap'


def partition_points(e, lo, hi):
    """all preimages R^{-j}(boundary) in (lo, hi), j < period — the itinerary is constant between them."""
    rho = 4 - 2 * e
    I = ivs(e)
    bds = {I['A0'][0], I['A1'][0], I['A2'][0]}
    pts = set()
    for b in bds:
        x = b
        for _ in range(2 * e.denominator + 4):
            if lo < x < hi:
                pts.add(x)
            x = wrap(x - rho, e)
    return sorted(pts)


def rationals(qlo, qhi):
    for q in range(qlo, qhi + 1):
        for p in range(1, q):
            if gcd(p, q) == 1 and Fr(1, 2) < Fr(p, q) < 1:
                yield Fr(p, q)


def analyse(G, check_walk=True, check_split=False, rng=None):
    e = 2 * G
    q = G.denominator
    L = (e - 1, Fr(1))
    pts = [L[0]] + partition_points(e, L[0], L[1]) + [L[1]]
    never_meas = Fr(0)
    pieces = []
    mism = []
    zchk = 0
    for a, b in zip(pts, pts[1:]):
        m = (a + b) / 2
        d = detector(e, m)
        pieces.append((a, b, d[0]))
        if d[0] == 'never':
            never_meas += b - a
        if check_walk:
            tests = [m]
            if rng is not None:
                tests.append(a + (b - a) * Fr(rng.randint(1, 999), 1000))
            for s in tests:
                d2 = detector(e, s)
                w = walk(e, s, cap=6 * q + 60)
                ok = (d2[0] == 'never' and w[0] == 'cap') or (d2[0] == 'close' and w == ('close', d2[1]))
                if not ok:
                    mism.append((str(G), str(s), d2, w))
                # z_j = p_2j = 2 n_j + X_j check on the walk's own states
                st, _ = walk_states(e, s, 2 * q + 6)
                X, n = s, 0
                for j in range(0, len(st), 2):
                    k1, k2, p = st[j]
                    if j + 1 >= len(st) and not (k1 == 0 and k2 == 0):
                        break
                    if j > 0 and k1 == 0 and k2 == 0:
                        break
                    if k1 != 0 or p != 2 * n + X:
                        mism.append((str(G), str(s), 'zcheck', j))
                        break
                    zchk += 1
                    n += f(X, e)
                    X = wrap(X + 4 - 2 * e, e)
    # orbit signs (hypothesis 1, 3): period sums over phases, by sampling midpoints of the h/2 grid of one period
    rho = 4 - 2 * e
    per = 0
    x = L[0] + Fr(1, 10 ** 6)
    sums = set()
    lastvisit_in_L = True
    for a, b, _ in pieces:
        y = (a + b) / 2
        X, S, P = y, 0, 0
        seq = []
        while True:
            seq.append(f(X, e))
            X = wrap(X + rho, e)
            P += 1
            if X == y:
                break
        S = sum(seq)
        sums.add((P, S))
        if S == 1:
            # last visit to level 0 in the bi-infinite periodic walk from y; the point after it must be in L
            cum = [0]
            for k in range((P + 3) * P):
                cum.append(cum[-1] + seq[k % P])
            last = max(k for k in range(len(cum)) if cum[k] == 0)
            # window of P+3 periods: min over a period is >= -P, so level 0 is never revisited after it
            z = y
            for _ in range(last + 1):
                z = wrap(z + rho, e)
            if not (L[0] < z < L[1]):
                lastvisit_in_L = False
            if detector(e, z)[0] != 'never':
                lastvisit_in_L = False
    res = dict(G=str(G), q=q, never_measure_in_L=str(never_meas), n_pieces=len(pieces), period_sums=sorted(sums),
               lastvisit_in_L_and_never=lastvisit_in_L, walk_mismatches=mism[:5], n_mism=len(mism), zchecks=zchk)
    if check_split:
        closed, opened = split_fans(e, cap=2 * q + 12, maxpieces=200000)
        cl_L = sum((min(hi, L[1]) - max(lo, L[0])) for lo, hi, _ in closed if hi > L[0])
        res['split_open_in_L'] = str((L[1] - L[0]) - cl_L)
        res['split_agrees'] = (L[1] - L[0]) - cl_L == never_meas
        # bounded cell count in L when closed (odd q): count closed cells in L
        res['split_cells_in_L'] = sum(1 for lo, hi, _ in closed if lo >= L[0])
    return res


def climber_check(G, nsamp, rng):
    """climbers s < e-1: run the FULL calculus (no stop at climb); at the first return to k1 in {0,1}, record p and whether the next step closes."""
    import math
    e = 2 * G
    out = []
    for _ in range(nsamp):
        s = (e - 1) * Fr(rng.randint(1, 9999), 10000)
        k1, k2, p = 0, 0, s
        climbed = False
        rec = None
        for n in range(4000):
            if p == 0:
                rec = ('tie',); break
            sg = 1 if p > 0 else -1
            k1n = -k1 + sg
            F = -p + k1n * e - k2
            delta = math.floor(F / (2 * sg) + Fr(1, 2))
            tn = F - 2 * sg * delta
            if abs(tn) >= 1:
                rec = ('tie',); break
            k2n = -k2 - 2 * sg * delta
            p = -p + 2 * (k1n * e + k2n)
            k1, k2 = k1n, k2n
            if k1 == 0 and k2 == 0:
                rec = ('close_without_return' if climbed else 'close_no_climb', n + 1); break
            if k1 not in (0, 1):
                climbed = True
            elif climbed:
                # first return to first pair: next step
                sg2 = 1 if p > 0 else -1
                k1x = -k1 + sg2
                F2 = -p + k1x * e - k2
                d2 = math.floor(F2 / (2 * sg2) + Fr(1, 2))
                k2x = -k2 - 2 * sg2 * d2
                rec = ('return', k1, 0 < p < e - 1, k1x == 0 and k2x == 0)
                break
        out.append(rec if rec else ('cap',))
    return out


def main():
    rng = random.Random(993)
    rows = []
    for G in rationals(2, 40):
        rows.append(analyse(G, check_walk=True, check_split=(G.denominator <= 30), rng=rng))
    # stratified 42..80: every q, two p's each (smallest and a random one)
    for q in range(41, 81):
        ps = [p for p in range(q // 2 + 1, q) if gcd(p, q) == 1]
        pick = sorted(set([ps[0], rng.choice(ps), ps[-1]]))
        for p in pick:
            rows.append(analyse(Fr(p, q), check_walk=True, check_split=False, rng=None))
    summ = {}
    for par in ('odd', 'even'):
        R = [r for r in rows if (r['q'] % 2 == 1) == (par == 'odd')]
        summ[par] = dict(
            n=len(R), qmax=max(r['q'] for r in R),
            closed=sum(1 for r in R if r['never_measure_in_L'] == '0'),
            open=sum(1 for r in R if r['never_measure_in_L'] != '0'),
            walk_mism=sum(r['n_mism'] for r in R), zchecks=sum(r['zchecks'] for r in R),
            split_rows=sum(1 for r in R if 'split_agrees' in r), split_agree=sum(1 for r in R if r.get('split_agrees')),
            lastvisit_ok=sum(1 for r in R if r['lastvisit_in_L_and_never']),
            period_sum_sets=sorted({tuple(s for _, s in r['period_sums']) for r in R}),
            never_over_q=sorted({str(Fr(r['never_measure_in_L']) * r['q']) for r in R}),
        )
    q40 = [r for r in rows if r['q'] <= 40]
    summ['q_le_40_count'] = len(q40)
    clim = []
    for G in [Fr(2, 3), Fr(3, 4), Fr(5, 8), Fr(7, 10), Fr(4, 7), Fr(9, 14), Fr(11, 16), Fr(7, 9), Fr(13, 20), Fr(17, 24)]:
        cc = climber_check(G, 40, rng)
        tally = {}
        for c in cc:
            tally[str(c)] = tally.get(str(c), 0) + 1
        clim.append((str(G), tally))
    summ['climbers'] = clim
    json.dump(dict(summary=summ, rows=rows), open('data/above_half.json', 'w'), indent=1, default=str)
    print(json.dumps(summ, indent=1, default=str))


if __name__ == '__main__':
    main()
