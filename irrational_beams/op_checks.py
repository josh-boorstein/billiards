"""[Deposit] Remark 4.5(b) (mode A: the roots of (ST) in the window at m < j, j <= 12, and their floating-point traces) and Section 5, the
second search (mode B: exact certificates of its finite partitions with G > 1/2 in panels m >= 3). Paper: "Irrational right
triangles with finitely many perpendicular beams". Research name: probes/s1084_op_checks.py, copied verbatim except imports
(deposit names), paths (data/ and figs/ under irrational_beams/) and this paragraph. Run through run_all.py.

s1084 — two cheap checks on the Theorem A note's open problems (queue s1083-b, user: *go ahead*).

(A) OP 1's remnant, Theorem A(ST) at m < j. [ST-FOLD] (§s1083 (6)) proves every m >= j + 1 and no root at m = j; st_fold's S3 found
    window roots at m < j ((7,3), (8,3), (9,3), (9,4), (10,3), (10,4)), partitions unexamined. Here: every window root of the (ST) equation
    eta_j = 0 for 3 <= m < j <= J, its float partition (trace_nb), and, if float-finite, the exact s973 certificate at the minimal
    polynomial of sigma (factor of T_j); report n, the fans' least step, and whether n = 2j.
(B) OP 4, finite partitions above G = 1/2 in panels m >= 3. The note's census keeps n <= 6 and finds none in panels 3-9; the K20 coincidence
    censuses (s973, s976) have float-finite points above 1/2 at m = 3, 5, 10, two of them already CERTIFIED (hardened, s976). Here: certify
    the s976 ones exactly (minpoly from the coincidence tag) and collect the hardened s973 rows.
PRE-REGISTERED. (A) could come out: no float-finite root (then OP 1 closes negatively at the traced roots: (ST)'s root at m < j is not a
finite partition), or finite with n = 2j (a further fold), or finite with another n. (B) could come out: the s976 points fail exact
certification (float artefacts) -> OP 4's evidence stays panels 1, 2, 3, 5. Control: (A) the m = j + 1 root of each j (certified in
s1083 st_fold, n = 2j) re-run through the same path; (B) the hardened s973 m = 3 row re-certified here from its tag.
PRIOR ART: general_triangles.md §s1083 (5)-(6) (S3 roots at m < j, "partitions not examined"); §s984 (7)(b) (K20 census: finite above 1/2
at a1 = 2-12, region-blind, float); note §5 table (n <= 6); rulings --grep 'm < j', 'G > 1/2', 'above G' -> nothing on these objects.
DATA: data/s973_coincidence_census_K20_certified_hardened.json (m = 3 n = 16, m = 5 n = 12, CERTIFIED); data/s976_census_ext_K20.json
(m = 3 n = 18, m = 10 n = 32, float only); data/s1083_st_fold.json (S3 rows).
Usage: python probes/s1084_op_checks.py A J | B   -> data/s1084_op_checks_{A,B}.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
import math
import sys

import sympy as sp
from mpmath import mp, mpf, pi

sys.path[:0] = ['probes']
import exact_partition as X

S = X.S
mp.dps = 40


def eta(j, a, m):                               # = data/scratch/s1083/st_below.eta (inlined: that module scans at import)
    e = pi - 2 * m * a
    return 1 - 2 / mp.sin(a) ** 2 * (mp.sin(j * a) ** 2 - mp.cos(a) * mp.sin(j * a) * mp.sin(e + (j - 1) * a))


def roots(j, m, N=4000):                        # = st_below.roots
    lo, hi = pi / (2 * m + 1), pi / (2 * m); out = []
    xs = [lo + (hi - lo) * k / N for k in range(1, N)]
    v = [eta(j, a, m) for a in xs]
    for k in range(len(xs) - 1):
        if v[k] * v[k + 1] < 0:
            a0, a1 = xs[k], xs[k + 1]
            for _ in range(80):
                mid = (a0 + a1) / 2
                if eta(j, mid, m) * eta(j, a0, m) > 0: a0 = mid
                else: a1 = mid
            out.append((a0 + a1) / 2)
    return out


def theta_poly(j, m):                           # = probes/s1083_st_fold.theta_poly (inlined: that module imports st_below)
    K = sp.Symbol('k')
    U = lambda n: sp.chebyshevu(n, K)
    p = sp.Poly(sp.expand(1 - 2 * U(j - 1) ** 2 + 2 * K * U(j - 1) * U(2 * m - j)), K)
    out = 0
    for (d,), c in p.terms():
        assert d % 2 == 0
        out += c * (S / 4) ** (d // 2)
    return sp.Poly(sp.expand(out), S)


def steps_of(word):                             # = st_below_shapes.steps_of
    blocks, cur = [], 0
    for c in word.split():
        if c == 'L1': blocks.append(cur); cur = 0
        else: cur += 1
    return [(b + 1) // 2 for b in blocks]


def window_roots(j, m):
    rts = roots(j, m)
    lo, hi = pi / (2 * m + 1), pi / (2 * m)
    if not rts and eta(j, lo, m) * eta(j, hi, m) < 0:          # root hugging an end, below the grid (s1083)
        a0, a1 = lo, hi
        for _ in range(200):
            mid = (a0 + a1) / 2
            if eta(j, mid, m) * eta(j, a0, m) > 0: a0 = mid
            else: a1 = mid
        rts = [(a0 + a1) / 2]
    return rts


def cert_root(j, m, a, budget):
    sig = 4 * mp.cos(a) ** 2
    P = theta_poly(j, m)
    fac = [f for f, _ in sp.factor_list(P.as_expr(), S)[1]]
    f = min(fac, key=lambda f: abs(sp.N(f.subs(S, sp.Float(str(sig), 40)), 30)))
    co = [int(c) for c in sp.Poly(f, S).all_coeffs()]
    x = float(2 * a / pi)
    row = dict(j=j, m=m, x=x, G=1 / x - m, minpoly=co, degree=len(co) - 1)
    seeds, r = X.float_seeds(x, eps=1e-12, budget=budget)
    if seeds is None:
        cov = sum(b[1] - b[0] for b in r['branches'])
        row.update(float_finite=False, n_float=len(r['branches']), n_capped=len(r['capped']), covered=cov)
        return row
    mp.dps = 130
    s130 = mpf(str(min([z for z in sp.Poly(f, S).nroots(n=130, maxsteps=1000) if z.is_real],
                       key=lambda z: abs(float(z) - float(sig)))))
    c = X.certify(sp.Poly(f, S).as_expr(), s130, seeds, verbose=False)
    mp.dps = 40
    bs = c['branches']
    ds = [min(steps_of(b['word'])) for b in bs]
    row.update(float_finite=True, certified=bool(c['CERTIFIED']), n=len(bs), least_steps=ds, nref=[b['nref'] for b in bs],
               ends=[round(b['hi'], 6) for b in bs], sign_margin=c['sign_margin'], unit=abs(co[-1]) == 1)
    return row


def run_A(J, budget=10 ** 8):
    rows = []
    for j in range(3, J + 1):
        for m in list(range(2, j)) + [j + 1]:                  # m = j + 1: control
            for a in window_roots(j, m):
                row = cert_root(j, m, a, budget); row['control'] = (m == j + 1)
                rows.append(row)
                print({k: row[k] for k in row if k not in ('ends', 'nref', 'minpoly')}, flush=True)
            json.dump(rows, open('data/op_checks_A.json', 'w'), indent=1, default=str)
    return rows


def run_B():
    rows = []
    for r in json.load(open('data/s973_coincidence_census_K20_certified_hardened.json')):
        x = r['x']; m = math.floor(1 / x); G = 1 / x - m
        if m >= 3 and G > 0.5:
            rows.append(dict(src='s973 hardened', x=x, m=m, G=G, n=len(r['branches_exact']), minpoly=r['minpoly'], certified=r['CERTIFIED'],
                             unit=r['unit'], irrational=r['irrational'], sign_margin=r['sign_margin'], tags=r['tags']))
    todo = [('s976', r) for r in json.load(open('data/s976_census_ext_K20.json'))['rows']]
    todo += [('s973 control', r) for r in json.load(open('data/s973_coincidence_census_K20.json'))['rows']
             if abs(r['x'] - 0.26291744223122) < 1e-9]
    for src, r in todo:
        x = r['x']; m = math.floor(1 / x); G = 1 / x - m
        if not (m >= 3 and G > 0.5 and r['finite']):
            continue
        co, tag = X.minpoly_at(r['tags'], r['sigma1'])
        row = dict(src=src, x=x, m=m, G=G, n_float=r['n9'], tags=r['tags'], minpoly=co, from_tag=tag)
        if co is None:
            row['certified'] = False; row['reason'] = 'no factor'
        else:
            row.update(X.arith(co, r['sigma1']))
            mp.dps = 130
            P = sum(sp.Integer(c) * S ** (len(co) - 1 - i) for i, c in enumerate(co))
            sig = min([z for z in sp.Poly(P, S).nroots(n=130, maxsteps=1000) if z.is_real], key=lambda z: abs(float(z) - r['sigma1']))
            c = X.certify(P, mpf(str(sig)), [0.5 * (b[0] + b[1]) for b in r['branches']], verbose=False)
            mp.dps = 40
            row.update(certified=bool(c['CERTIFIED']), n=len(c['branches']), sign_margin=c['sign_margin'],
                       least_steps=[min(steps_of(b['word'])) for b in c['branches']], nref=[b['nref'] for b in c['branches']])
        rows.append(row)
        print({k: row[k] for k in row if k not in ('nref', 'least_steps')}, flush=True)
    json.dump(rows, open('data/op_checks_B.json', 'w'), indent=1, default=str)
    return rows


if __name__ == '__main__':
    if sys.argv[1] == 'A':
        run_A(int(sys.argv[2]))
    else:
        run_B()
