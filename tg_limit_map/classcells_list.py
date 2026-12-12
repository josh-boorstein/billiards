"""[Deposit] Corollary 3.7 of III (and the remark after it): at every class point the cells -- positions, lengths, closing times -- are those
listed, checked against the exact leg at every class point with q <= 600 (`python classcells_list.py 600 --all`), with controls.
Paper III: "The limit map of perpendicular beams in right triangles III: one continued-fraction rule for the staying finite points
on the bottom strip of every scale". Research name: probes/s1100_classcells_list.py, copied verbatim except imports (deposit
names), paths (data/ and figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through
run_all.py.

s1100 (queue s1092-c) — III `lem:classcells` read through [AK26] Prop 5.4 (`prop:cells`): the cells of T_G at a class
point listed explicitly, with closing times, and the A-graze located directly (no parity argument).

OBJECT. A class point G* = r/q of III (eq:rule), scale K >= -1: xi* = 1/(2G*) = [c; a_1, ..., a_n], c = (K+2)(K+3) - 1,
n odd, a_1 odd, a_2..a_n even; theta_0 = xi* - c = [0; a_1, ..., a_n] = P_n/Q_n (Q_n = r). B = (K+2)^2 G*, s_K = (K+1)(K+2) 2G*.
III Step 1: the cells in (s_K, 4B - 1) are the images under s = 4B - 1 - 2G* v of the cells of A(theta_0) in W(theta_0).
III Step 3: a cell above s_K closes at hit ell_TG = 2N + 4K + 6, N = # F-steps of room 0's excursion; II lem:timelaw: N = p-hat
at the UNREDUCED theta-hat = xi* = theta_0 + c, so by [AK26] Lemma 5.3 (P): N = ell + c (tau - 1), (tau, ell) the displacement
of the cell at theta_0. [AK26] Prop 5.4: the W-cells are the odd blocks i, j-th cell (tau, ell) = (m Q_{i-1} + Q_{i-2},
m P_{i-1} + P_{i-2}), m = 2j (i = 1), 2j - 1 (i >= 2); the gluing cell C_g (top of W) is the last cell of block n:
(tau, ell) = (Q_n - Q_{n-1}, P_n - P_{n-1}).
CLAIMS (derived on paper s1100 from the three cited results, before this run):
 (A) positions: the cells of T_{G*} in (s_K, 4B - 1) are exactly the s-images of the odd-block cells of Prop 5.4 (width 4G* D_{i-1});
 (B) closing times: each such cell closes at hit 2(ell + c(tau - 1)) + 4K + 6;
 (C) the A-graze directly: core end - nu_0 = (P_n - 2P_{n-1}) + c (Q_n - 2Q_{n-1} - 1)  (>= 0 on the class: a_n >= 2), where
     nu_0 = q/2 - (K+1)(K+2) and the core is hits 2K+3 .. 2K+3+2N of C_g.  (C) >= 0 is the direct comparison III lacks.
PRE-REGISTERED. Could come out otherwise: the chart orientation (v -> s reversing) or the unreduced shift in N could be wrong —
CONTROLS: (A') the non-reversed chart s = s_K + 2G* v must fail; (B') N = ell (no c(tau - 1)) must fail at every K >= 0 point.
PRIOR ART: queue s1092-c (this item; the direct comparison "never found", audits/s1092_referee_TG1B_b.md B8, s1075 B9, s1090 R10);
 probes/s1055_classcells_period.py (bounds N < q/2 - T_K, slack down to 1; measured, no closed form for N);
 rulings.py --grep "core length" -> none, --grep "a-graze" -> nothing on T_G; general_triangles.md §s1097 (5)-(6) (the list,
 not carried to T_G); archive s1092: ell(C_g) = q/2 at only 2 of 180 class points.
DATA: data_index.py --grep classcells -> none (sampled); exact Fractions, class points from probes/s1052_class_k1.generated.
 (D), added after the first run: (B), (C) rewritten in the numerators p'_m of the convergents of xi* (p'_{-1} = 1, p'_0 = c,
 p'_n = q/2): cell (i, j) closes at 2(m p'_{i-1} + p'_{i-2}) - 2(K+1)(K+2); core end - nu_0 = p'_n - 2p'_{n-1} - c.
RESULT (s1100, QMAX = 2000): 946 class points (K = -1..4; CF length 1: 42, 3: 483, 5: 421); (A), (B), (C), (D) 946/946;
 controls: (A') 41/946, (B') 0/303 at K >= 0; rungs close at 2j + 2, the top cell at 2K + 4; min (C) slack 1 (theta_0 = 1/3).
 --all, QMAX = 600 (every class point, no digit bound): 621 points (K to 7, digits to 299), 621/621; controls 67/621, 0/116.
Usage: python probes/s1100_classcells_list.py [QMAX=400] [--all] -> data/s1100_classcells_list[_all].json
 (--all: every class point with q <= QMAX, no digit bound, by enumerating r/q)
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import json
import sys
from fractions import Fraction as Fr

from class_k1 import generated
from finite_atlas import cells_at


def cf(x):
    out = []
    while True:
        a = x.numerator // x.denominator
        out.append(a)
        x -= a
        if x == 0:
            return out
        x = 1 / x


def convs(a):
    P, Q = [1, 0], [0, 1]                      # index -1, 0
    for x in a:
        P.append(x * P[-1] + P[-2])
        Q.append(x * Q[-1] + Q[-2])
    return (lambda m: P[m + 1]), (lambda m: Q[m + 1])


def ak_cells(th, a):
    """[AK26] Prop 5.4: list of (block i, (v_lo, v_hi), (tau, ell)) for every cell of A(th)."""
    p_, q_ = convs(a)
    D = lambda m: abs(q_(m) * th - p_(m))
    out, L, U = [], Fr(0), Fr(1)
    for i in range(1, len(a) + 1):
        w = 2 * D(i - 1)
        k = (a[0] - 1) // 2 if i == 1 else a[i - 1] // 2
        for j in range(1, k + 1):
            m = 2 * j if i == 1 else 2 * j - 1
            tl = (m * q_(i - 1) + q_(i - 2), m * p_(i - 1) + p_(i - 2))
            iv = (L + (j - 1) * w, L + j * w) if i % 2 else (U - j * w, U - (j - 1) * w)
            out.append((i, iv, tl))
        if i % 2:
            L += k * w
        else:
            U -= k * w
    return out


def check(G, K):
    q = G.denominator
    c = (K + 2) * (K + 3) - 1
    xi = 1 / (2 * G)
    th0 = xi - c
    a = cf(1 / th0)
    n = len(a)
    p_, q_ = convs(a)
    B = (K + 2) ** 2 * G
    sK = (K + 1) * (K + 2) * 2 * G
    top = 4 * B - 1
    cells, status = cells_at(G, cap=8 * q + 200)
    assert status == 'finite', (G, status)
    meas = sorted((Fr(x['lo']), Fr(x['hi']), x['ell']) for x in cells)
    mid = [x for x in meas if sK <= x[0] and x[1] <= top]
    W = [x for x in ak_cells(th0, a) if x[0] % 2 == 1]
    predA = sorted((top - 2 * G * hi, top - 2 * G * lo, 2 * (l + c * (t - 1)) + 4 * K + 6) for _, (lo, hi), (t, l) in W)
    okA = [(x[0], x[1]) for x in mid] == [(x[0], x[1]) for x in predA]
    okB = okA and [x[2] for x in mid] == [x[2] for x in predA]
    # control (A'): the unreversed chart s = s_K + 2G* v, scored on positions AND closing times (positions alone are often
    # reflection-symmetric inside W, so they cannot discriminate there)
    unrev = sorted((sK + 2 * G * lo, sK + 2 * G * hi, 2 * (l + c * (t - 1)) + 4 * K + 6) for _, (lo, hi), (t, l) in W)
    ctlA = unrev == mid
    ctlB = okA and [x[2] for x in mid] == sorted_ell_noshift(W, K, top, G)
    # (C): gluing cell = lowest cell above s_K
    g = mid[0]
    N = (g[2] - 4 * K - 6) // 2
    core_end = 2 * K + 3 + 2 * N
    nu0 = q // 2 - (K + 1) * (K + 2)
    formC = (p_(n) - 2 * p_(n - 1)) + c * (q_(n) - 2 * q_(n - 1) - 1)
    okC = (core_end - nu0 == formC) and formC >= 0
    # (D) the same in the numerators p'_m of the convergents of xi* = [c; a_1..a_n] (p'_{-1} = 1, p'_0 = c, p'_n = q/2):
    #     window cell (i, j) closes at 2(m p'_{i-1} + p'_{i-2}) - 2(K+1)(K+2); core end - nu0 = p'_n - 2 p'_{n-1} - c
    pp = [1, c]
    for x in a:
        pp.append(x * pp[-1] + pp[-2])
    P_ = lambda m: pp[m + 1]
    predD = sorted((top - 2 * G * hi, 2 * (mm * P_(i - 1) + P_(i - 2)) - 2 * (K + 1) * (K + 2))
                   for (i, (lo, hi), _tl), mm in zip(W, mult(a)))
    okD = (P_(n) == q // 2 and [x[2] for x in mid] == [x[1] for x in predD]
           and core_end - nu0 == P_(n) - 2 * P_(n - 1) - c)
    rungs = [x[2] for x in meas if x[1] <= sK]
    topc = [x[2] for x in meas if x[0] >= top]
    return dict(G=str(G), K=K, q=q, a=a, ncells=len(meas), okA=okA, okB=okB, okC=okC, okD=okD, ctlA=ctlA, ctlB=ctlB,
                slackC=formC, rung_ell=rungs, top_ell=topc, glue_ell=g[2])


def mult(a):
    """the multipliers m of the odd-block cells, in the order ak_cells emits them"""
    out = []
    for i in range(1, len(a) + 1):
        k = (a[0] - 1) // 2 if i == 1 else a[i - 1] // 2
        if i % 2:
            out += [2 * j if i == 1 else 2 * j - 1 for j in range(1, k + 1)]
    return out


def sorted_ell_noshift(W, K, top, G):
    pr = sorted((top - 2 * G * iv[1], 2 * tl[1] + 4 * K + 6) for _, iv, tl in W)
    return [x[1] for x in pr]


def all_class(qmax):
    """EVERY class point with q <= qmax (no digit bound; s1052's `generated` caps a_1 <= 15, a_i <= 12, n <= 5)."""
    cs = {(K + 2) * (K + 3) - 1: K for K in range(-1, 40)}
    out = []
    for q in range(4, qmax + 1, 4):
        for r in range(1, q, 2):
            G = Fr(r, q)
            if G.denominator != q:
                continue
            a = cf(1 / (2 * G))
            if a[0] in cs and len(a) >= 2:
                t = a[1:]
                if len(t) % 2 == 1 and t[0] % 2 == 1 and all(x % 2 == 0 for x in t[1:]) and t[-1] >= 2:
                    out.append((G, cs[a[0]]))
    return out


def main(qmax, full=False):
    rows = []
    pts = all_class(qmax) if full else [(G, K) for K in range(-1, 5) for G in sorted(generated(K, qmax))]
    for G, K in pts:
        rows.append(check(G, K))
    n = len(rows)
    tally = {k: sum(r[k] for r in rows) for k in ('okA', 'okB', 'okC', 'okD', 'ctlA', 'ctlB')}
    nK0 = sum(1 for r in rows if r['K'] >= 0)
    ctlB_K0 = sum(r['ctlB'] for r in rows if r['K'] >= 0)
    rung_ok = all(r['rung_ell'] == [2 * j + 2 for j in range(r['K'] + 1)] for r in rows)
    top_ok = all(r['top_ell'] == [2 * r['K'] + 4] for r in rows)
    minC = min(r['slackC'] for r in rows)
    eqC = [r['G'] for r in rows if r['slackC'] == 0]
    print(f"class points ({'ALL' if full else 'generated, K=-1..4'}), q<={qmax}: {n} (K>=0: {nK0}); "
          f"max K {max(r['K'] for r in rows)}, max digit {max(max(r['a']) for r in rows)}, max n {max(len(r['a']) for r in rows)}")
    print(f"(A) positions {tally['okA']}/{n}   (B) closing times {tally['okB']}/{n}   (C) core end - nu0 formula {tally['okC']}/{n}   (D) convergent-numerator form {tally['okD']}/{n}")
    print(f"controls: (A') unreversed chart (positions + times) passes {tally['ctlA']}/{n};  (B') no shift passes {ctlB_K0}/{nK0} at K>=0")
    print(f"rungs ell = 2j+2: {rung_ok};  top cell ell = 2K+4: {top_ok};  min (C) slack {minC}, equality at {eqC[:6]} ({len(eqC)})")
    ok = tally['okA'] == tally['okB'] == tally['okC'] == tally['okD'] == n and ctlB_K0 == 0 and tally['ctlA'] < n / 2
    print("ALL_OK" if ok else "FAIL")
    json.dump(dict(qmax=qmax, full=full, n=n, tally=tally, rows=rows),
              open('data/classcells_list%s.json' % ('_all' if full else ''), 'w'), indent=0)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 400, full='--all' in sys.argv)
