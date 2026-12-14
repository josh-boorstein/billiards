"""[Deposit] Helper: G_of (the class point of given digits) and e2_at (the itinerary-sum e_2 of the correspondence paper's Theorem 5.2, via
strip_lift.e2_closed), imported by the gluing note's scripts. Paper: "Irrational right triangles with finitely many perpendicular
beams: the angle equations of a continued-fraction class are matrix products" (the gluing note, in preparation). Research name:
probes/s1106_e2_digit_poly.py, copied verbatim except imports (deposit names) and this paragraph; imported only (its main block, a
research check with research paths, is not run).

s1106 (user: check the e2-in-the-digits idea properly and file it as a candidate): is Theorem L's second-order coefficient
e2 on the class of beamcorr (eq:rule) a POLYNOMIAL in one CF digit along a row?

WHY. e2 = -gamma2/gamma'(e*), gamma' = q/2, gamma2 = sum_{K+2 <= i < h} (-1)^i f(x_i) + boundary term, f(x) = x(x^2+2)/3,
x_i = k1_i e* + k2_i along the gluing cell (beamcorr thm:striplift; probes/s1005_strip_lift.e2_closed). If the renormalization
of [CF-SELFSIM] (T_G III prop:renorm (S)) carries the gluing itinerary as a substitution, gamma2 is a signed sum of cubes over
a word whose blocks repeat a number of times linear in a digit, so the integer N := 48 Q^3 e2 (Q := q/4 at K = -1; we use
q^3 e2 at every K) should be a polynomial of BOUNDED degree in each digit. Test: fit degree d on d+1 points, predict the rest
exactly; report the least such d (None = not polynomial on the row).
PREDICTION (fixed before the run): degree 4 in the varied digit on every row. Scale -1 rows were the exploratory first look
(s1106 scratch, 9/9 rows degree 4); the K = 0, 1 rows below were added after it, with the prediction stated first.
RESULT OF THE FIXED PREDICTION: held at K = -1 (9/9), FAILED at K = 0, 1 (0/8) -- the q^3 normalization is wrong there: the
denominator of e2 grows like q^4 (s1005: Z = 6(q/2)^3 gamma2 is an integer and e2 = -gamma2/(q/2); at K = -1 a factor Q of Z
cancels, which is [E2-ODD]'s N/(48Q^3)). POST HOC re-test (the second column, deg_Z): q^4 e2, where the recursion picture
predicts degree 5 (4 after that cancellation at K = -1).
COULD FAIL: floor / residue effects in the renormalization block, or degree growing with the row depth.
CONTROL (must fire): the same search on e2, e2*q^2 and e2*(q+4)^3, which are not polynomial if N is.
PRIOR ART: rulings.py --grep e2 / 'second-order coefficient' / 'gluing curve' / renorm / kappa -> nothing on e2 in the digits;
general_triangles.md §s988 (2) (the suggestion "Prop renorm's (S) may give it recursively in the CF digits", never followed),
[E2-ST-ROW] (the one-digit row, quartic N = (4j^2-1)(2j^2+1)), §s990 (6) (a quartic interpolated on the room-1 family below 1/4,
not the class), [E2-ODD] / [STRIP-LIFT] (parity only); s1005's 'e2 closed form' is the itinerary sum, not a digit formula;
cf_width_laws.md §s664 (the LINEAR time law w -> eps K^T w, the order-0 analogue: hit counts recursive in the digits).
DATA: data_index.py --grep e2 -> no store column for Theorem L's e2 (hits are unrelated 'E2' keys);
data/scratch/s988/e2_class.json (15 class points, Q <= 12) reproduced by the sympy cross-check here.
Output data/s1106_e2_digit_poly.json."""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json, re, time
from fractions import Fraction as Fr
import lift_check as L
from tower_lift import from_cf
from lift_shapes import shape_of
from strip_lift import e2_closed


def G_of(K, digits):
    """digits = the CF of theta* = 4(1/2 - G) at K = -1, or of xi* - c_K = [0; a1, ...] at K >= 0."""
    if K == -1:
        return Fr(1, 2) - from_cf(digits) / 4
    c = (K + 2) * (K + 3) - 1
    return 1 / (2 * (c + from_cf(digits)))


def e2_at(K, digits, sym=False):
    G = G_of(K, digits); q = G.denominator; e = 2 * G
    opened, fans, shape = shape_of(G)
    assert opened == 0, (K, digits)
    chk = L.check(str(G), shape, e)
    assert chk['ok'], (K, digits, chk.get('why'))
    gf = chk['glue_fan'][0]
    tl = chk['ends'][gf]['tight_lo']
    if K == -1:
        h, eps = q // 2, -1
    else:
        h = int(re.findall(r'\d+', tl[1])[0]); eps = -1 if tl[1].endswith('>-1') else 1
        assert h == q // 2 - (K + 1) * (K + 2)
    e2, gp, g2 = e2_closed(L.expand(shape[gf]), e, K, h, eps)
    assert gp == Fr(q, 2)
    out = dict(K=K, digits=digits, G=str(G), q=q, e2=e2)
    if sym:
        so = L.second_order(shape, e)
        out['sym_ok'] = Fr(so['e2']) == e2
    return out


def lagrange(xs, ys, x):
    tot = Fr(0)
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        t = Fr(yi)
        for j, xj in enumerate(xs):
            if j != i: t *= Fr(x - xj, xi - xj)
        tot += t
    return tot


def least_degree(ks, ys):
    for d in range(0, len(ks) - 3):          # at least 3 held-out points
        if all(lagrange(ks[:d + 1], ys[:d + 1], ks[j]) == ys[j] for j in range(d + 1, len(ks))):
            return d
    return None


A = list(range(1, 12)); ODD = list(range(1, 22, 2)); EVEN = list(range(2, 23, 2))
M4_1 = list(range(1, 42, 4)); M4_0 = list(range(4, 45, 4))
ROWS = [  # (K, name, template, k values)
    (-1, '[0;k,1] (ST)', lambda k: [k, 1], A),
    (-1, '[0;1,k] k=1(4)', lambda k: [1, k], M4_1),
    (-1, '[0;k,5]', lambda k: [k, 5], A),
    (-1, '[0;2,k] k=1(4)', lambda k: [2, k], M4_1),
    (-1, '[0;1,4,k,1]', lambda k: [1, 4, k, 1], A),
    (-1, '[0;1,k,1,1] k=0(4)', lambda k: [1, k, 1, 1], M4_0),
    (-1, '[0;k,4,1,1]', lambda k: [k, 4, 1, 1], A),
    (-1, '[0;2,4,1,k] k=1(4)', lambda k: [2, 4, 1, k], M4_1),
    (-1, '[0;1,4,2,k] k=1(4)', lambda k: [1, 4, 2, k], M4_1),
    (0, '[5;k] k odd', lambda k: [k], ODD),
    (0, '[5;k,2,2] k odd', lambda k: [k, 2, 2], ODD),
    (0, '[5;1,k,2] k even', lambda k: [1, k, 2], EVEN),
    (0, '[5;1,2,k] k even', lambda k: [1, 2, k], EVEN),
    (0, '[5;3,4,k] k even', lambda k: [3, 4, k], EVEN),
    (1, '[11;k] k odd', lambda k: [k], ODD),
    (1, '[11;1,k,2] k even', lambda k: [1, k, 2], EVEN),
    (1, '[11;3,2,k] k even', lambda k: [3, 2, k], EVEN),
]

if __name__ == '__main__':
    t0 = time.time(); res = []
    for K, name, tpl, ks in ROWS:
        pts = [e2_at(K, tpl(k), sym=(i == 0)) for i, k in enumerate(ks)]
        qs = [p['q'] for p in pts]
        N = [p['e2'] * p['q'] ** 3 for p in pts]
        Z = [p['e2'] * p['q'] ** 4 for p in pts]
        row = dict(K=K, row=name, ks=ks, q=qs, Nq3=[str(x) for x in N], Zq4=[str(x) for x in Z], sym_ok=pts[0]['sym_ok'],
                   Zq4_int=all(z.denominator == 1 for z in Z),
                   deg_N=least_degree(ks, N), deg_Z=least_degree(ks, Z),
                   ctrl_e2=least_degree(ks, [p['e2'] for p in pts]),
                   ctrl_e2q2=least_degree(ks, [p['e2'] * p['q'] ** 2 for p in pts]),
                   ctrl_e2q4=least_degree(ks, [p['e2'] * (p['q'] + 4) ** 3 for p in pts]),
                   sign_changes=sum(1 for a, b in zip(N, N[1:]) if (a > 0) != (b > 0)))
        res.append(row)
        print(f"K={K:2d} {name:22s} q={qs[0]}..{qs[-1]:<6d} sym={row['sym_ok']} deg(q^3 e2)={row['deg_N']} deg(q^4 e2)={row['deg_Z']} int={row['Zq4_int']} "
              f"ctrl={row['ctrl_e2']},{row['ctrl_e2q2']},{row['ctrl_e2q4']} signchg={row['sign_changes']} {time.time() - t0:.0f}s",
              flush=True)
    json.dump(res, open('data/s1106_e2_digit_poly.json', 'w'), indent=1)
    nz = sum(r['deg_Z'] is not None for r in res); print(f"q^4 e2 polynomial on {nz}/{len(res)} rows, degrees {sorted(set(r['deg_Z'] for r in res), key=str)}")
    n4 = sum(r['deg_N'] == 4 for r in res); nc = sum(r['ctrl_e2'] is None and r['ctrl_e2q2'] is None and r['ctrl_e2q4'] is None for r in res)
    print(f'SUMMARY: degree 4 on {n4}/{len(res)} rows; controls fire on {nc}/{len(res)}; sympy cross-check {sum(r["sym_ok"] for r in res)}/{len(res)}')
