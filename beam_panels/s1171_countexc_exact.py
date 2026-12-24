"""[Deposit] CNT, Section 6 item 1, second paragraph (the exact certificate in Q(y_k), k <= 12). Run by run_count.py. Paper: CNT =
"Perpendicular beams in right triangles: for all but countably many acute angles between pi/(2m + 2) and pi/(2m + 1), exactly m
beams stay in the first pair of levels" (in preparation).
Research name: probes/s1171_countexc_exact.py, copied verbatim except the import of _setup and this paragraph.

s1171 keeper: EXACT certificate for tgcount Remark `rem:countexc` at cos 2alpha = y_k, k = 1..K (referee A R4, user option 1).

Every point met by F (Lemma `lem:F`) from a cut is an integer combination of u_0..u_m, and u_n = 1 + 2 sum_{i<=n} T_i(y),
y = cos 2alpha, so every identity or sign below is that of a polynomial in y at the root y_k of
Q_k(y) = 8k y^3 + (8k+4) y^2 - (6k+2) y - (4k+1).
Certified, per k:
  (0) Q_k is irreducible over Q (sympy factor_list), so a polynomial of degree < 3 vanishes at y_k only if it is 0;
  (1) for each interior cut, its backward F-orbit: at every step the point lies STRICTLY inside the window used -- each margin
      (point minus window end) reduced mod Q_k is a NON-ZERO polynomial (exact), and its sign is read at 40 digits, where the
      smallest |margin| is reported (it must exceed the working error by many orders);
  (2) the cut whose orbit enters I: the entry point lies strictly inside I = (u_m, u_0) (same certificate);
  (3) the other two cuts: the orbit reaches a window end u_t, and value - u_t reduces to 0 mod Q_k EXACTLY (a connection);
  (4) a periodic interval: the itinerary of a trapped point for 6k + 2 steps has displacement exactly 0 mod Q_k, uses no return
      rule (so its orbit never meets I: the set is missed by every staying launch), and the point's distance to every window end
      along the itinerary (40 digits, reported) is positive, so an interval of positive length shares the itinerary.
Then Proposition `prop:cutcount` (2) gives cells = m - kappa = 4 - 2 = 2.
Output: data/s1171_countexc_exact.json.  Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1171_countexc_exact.py [K]
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import json
import sys

import mpmath as mp
import sympy as sp

from s1171_countexc import System, y_k

mp.mp.dps = 40
Y = sp.Symbol('y')


def u_poly(n):
    if n == -1:
        return sp.Integer(-1)
    return sp.expand(1 + 2 * sum(sp.chebyshevt(i, Y) for i in range(1, n + 1)))


class Exact:
    def __init__(self, S, Q):
        self.S, self.Q = S, sp.Poly(Q, Y)
        self.up = {n: u_poly(n) for n in range(-1, S.m + 1)}
        self.min_margin = mp.inf

    def poly(self, vec):
        return sp.expand(sum(c * self.up[n] for n, c in vec.items() if c))

    def red(self, vec):
        return sp.Poly(self.poly(vec), Y).rem(self.Q)

    def num(self, vec):
        return sum(c * self.S.u[n] for n, c in vec.items() if c)

    def certify_inside(self, vec, lo_n, hi_n):
        """vec strictly inside (u_lo, u_hi): both margins non-zero mod Q (exact) and of the right sign (40 digits)."""
        for n, sgn in ((lo_n, 1), (hi_n, -1)):
            d = dict(vec)
            d[n] = d.get(n, 0) - 1
            if self.red(d).is_zero:
                return False
            val = self.num(d) * sgn
            if val <= 0:
                return False
            self.min_margin = min(self.min_margin, abs(val))
        return True


def add(a, b, s=1):
    out = dict(a)
    for n, c in b.items():
        out[n] = out.get(n, 0) + s * c
    return {n: c for n, c in out.items() if c}


def v(n):
    return {n - 1: 1, n: 1}


def finv_exact(E, vec, st):
    """One inverse step; returns (vec', st', window ends) or (None, end_index) at a window end."""
    S, m = E.S, E.S.m
    p = E.num(vec)
    ends = ([m - h for h in range(S.Hc + 2)] if st == 'E' else [m] + list(range(0, S.j + 1)))   # F^{-1}'s window ends here
    near = [n for n in ends if abs(S.u[n] - p) < mp.mpf('1e-25')]
    if near:                       # at a window end (numerically); the caller decides exactly
        return None, near[0]
    if st == 'E':
        for h in range(S.Hc + 1):
            lo, hi = m - h, m - h - 1
            if S.u[lo] < p < S.u[hi]:
                return add(v(m - h), vec, -1), 'O', (lo, hi)
    else:
        if S.u[m] < p < S.u[0]:
            return dict(vec), 'E', (m, 0)
        for h in range(1, S.j + 1):
            if S.u[h - 1] < p < S.u[h]:
                return add(v(h), vec, -1), 'E', (h - 1, h)
    t = min(range(-1, m + 1), key=lambda n: abs(S.u[n] - p))
    return None, t


def cert_k(k, cap=2000):
    y = y_k(k)
    alpha = mp.acos(y) / 2
    x = mp.pi / alpha
    m = int(mp.floor((x - 1) / 2))
    S = System(m, alpha)
    Q = 8 * k * Y**3 + (8 * k + 4) * Y**2 - (6 * k + 2) * Y - (4 * k + 1)
    irreducible = len(sp.factor_list(Q)[1]) == 1 and sp.factor_list(Q)[1][0][1] == 1
    E = Exact(S, Q)
    cuts = [(n, 'O') for n in range(S.j + 1, m)] + [(n, 'E') for n in range(0, S.j)]
    res = []
    for n0, st0 in cuts:
        vec, st, ok, fate, steps = {n0: 1}, st0, True, None, 0
        for steps in range(1, cap + 1):
            r = finv_exact(E, vec, st)
            if r[0] is None:
                t = r[1]
                exact = E.red(add(vec, {t: 1}, -1)).is_zero
                fate = ('connection to u_%d' % t) if exact else 'window end NOT exact'
                ok = ok and exact
                break
            nvec, nst, (lo, hi) = r
            ok = ok and E.certify_inside(vec, min(lo, hi, key=lambda n: S.u[n]), max(lo, hi, key=lambda n: S.u[n]))
            vec, st = nvec, nst
            if st == 'O' and S.u[m] < E.num(vec) < S.u[0]:
                ok = ok and E.certify_inside(vec, m, 0)
                fate = 'enters I'
                break
        res.append({'cut': n0, 'stage': st0, 'fate': fate, 'steps': steps, 'certified': bool(ok)})
    # (4) periodic interval: a trapped point found numerically, itinerary certified exactly
    from s1171_countexc import trapped_set
    T = trapped_set(S, N=400)
    per = None
    if T.get('period'):
        p0 = None
        N = 400
        for i in range(N):
            q = S.lo + (S.hi - S.lo) * (i + mp.mpf('0.5')) / N
            qq, ss, hit = q, 'O', False
            for _ in range(3000):
                if S.in_I(qq, ss):
                    hit = True
                    break
                rr = S.Finv(qq, ss)
                if rr is None:
                    hit = True
                    break
                qq, ss = rr
                if ss == 'O' and abs(qq - q) < mp.mpf('1e-25'):
                    break
            if not hit:
                p0 = q
                break
        # itinerary of p0 forward for P steps, symbolic with p0 as a free point: x -> c - x alternately
        P = T['period']
        sgn, disp, p, st, ok, uses_return = 1, {}, p0, 'O', True, False
        pmargin = mp.inf
        for _ in range(P):
            r = S.F(p, st)
            lab = r[2]
            if lab == ('R',):
                ends = (S.u[m], S.u[0])
            elif lab[0] == 'O':
                ends = (S.u[m - lab[1]], S.u[m - lab[1] - 1])
            else:
                ends = (S.u[lab[1] - 1], S.u[lab[1]])
            pmargin = min(pmargin, min(abs(p - ends[0]), abs(p - ends[1])))
            if lab == ('R',):
                uses_return = True
                c = {}
            elif lab[0] == 'O':
                c = v(m - lab[1])
            else:
                c = v(lab[1])
            if lab != ('R',):
                sgn, disp = -sgn, add(c, disp, -1)   # x' = c - (sgn x + disp) = (-sgn) x + (c - disp)
            p, st = r[0], r[1]
        exact_zero = (sgn == 1) and E.red(disp).is_zero if disp else (sgn == 1)
        per = {'period': P, 'returns_to_identity_exactly': bool(exact_zero), 'uses_return_rule': uses_return,
               'itinerary_margin': float(pmargin),
               'trapped_O_fraction': T['O_fraction_trapped']}
    return {'k': k, 'm': m, 'e': float(x - 2 * m), 'Q_irreducible': bool(irreducible), 'cuts': res,
            'min_margin': float(E.min_margin), 'periodic': per}


def main(K=12):
    rows = []
    for k in range(1, K + 1):
        r = cert_k(k)
        rows.append(r)
        fates = '; '.join('%s%d %s (%d)%s' % (c['stage'], c['cut'], c['fate'], c['steps'], '' if c['certified'] else ' !!')
                          for c in r['cuts'])
        pr = r['periodic']
        print(f"k={k} m={r['m']} irreducible={r['Q_irreducible']} | {fates} | min margin {r['min_margin']:.1e} | "
              f"period {pr and pr['period']} (margin {pr and pr['itinerary_margin']:.1e}) exact-identity {pr and pr['returns_to_identity_exactly']} "
              f"return-rule {pr and pr['uses_return_rule']}", flush=True)
    with open('data/s1171_countexc_exact.json', 'w') as f:
        json.dump(rows, f, indent=1)


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 12)
