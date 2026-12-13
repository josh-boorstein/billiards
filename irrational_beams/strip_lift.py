"""[Deposit] Section 7, "On the class": at the 307 points of the class with q <= 1200, 0 <= K <= 5, every step of the proof of Theorem 5.2
checked exactly (19 checks), e_2 in closed form (negative at 13), and the kink by exact second differences of the cell ends. Also
imported by strip_lift_km1.py (K = -1). Paper: "Non-degenerate finite points of a limit map lift to irrational right triangles
with finitely many perpendicular beams" (in preparation). Research name: probes/s1005_strip_lift.py, copied verbatim except
imports (deposit names), paths (data/ and figs/ under irrational_beams/) and this paragraph. Run through run_all.py. Input
data/lift_strips.json (research data/scratch/s1004/step2/lift_strips.json, control (c1)).

s1005 — `s1004-d`: does EVERY point of the [W-CF-K] class (the in-range finite points on the BOTTOM strip of ladder panel K >= 0,
`1/(2G) = [c; a1, ..., an]`, c = (K+2)(K+3) - 1, n odd, a1 odd, a2..an even) satisfy Theorem L's hypotheses with e2 != 0 (so lift to
IRRATIONAL angles with finite partitions)?  This is the keeper for the hand proof in general_triangles.md §s1005.

PRE-REGISTERED (s1005, before this run; the first look `data/scratch/s1005/junc.py`, `lens.py`, `e2par.py` saw 32 points q <= 340, K <= 3):
 (W1) Theorem L's non-degenerate pattern (s979_lift.check) holds; the gluing cell is the LOWEST climbing cell, its lower end is the
      ladder threshold s_K = (K+1)(K+2)e*, its designated pair there is {dir_{K+2} (p_{K+1} = 0), t_h = +-1} with h = q/2 - (K+1)(K+2),
      and g' = +-q/2.
 (W2) every cell is in range (delta <= 0); the gluing word is prefix (hits 1..2K+2, k1 = 1,-2,3,...,+-(K+2),...,-2; k2 = 0) + core
      (hits 2K+3..2K+3+2N: k1 = 1 at odd, 0 at even hits, sg = +) + 2K+3 suffix hits (k2 = 0), with N = p^ := p_red + c(tau - 1),
      (tau, p_red) = M(2,1), M the Ralston-chain matrix of theta0 = b/p (R2 = [[1,2],[0,1]], D = [[1,0],[1,-1]]), and (p, b) = M(3,1);
      so ell = 2p^ + 4K + 6.
 (W3) the bounds h <= 2K+2+2N < 2K+3+2N < h + q and T + N < q (T = (c+1)/2); the chain invariant: X = 1 => Y = 1 at W-states,
      (X, Y) = M(1,1); equality h = 2K+2+2N iff X = 1.
 (W4) e2 (exact, Theorem L, via the closed form below) != 0, equal to s979_lift.second_order (independent sympy) on the q <= 110 points;
      M := 6(q/2)^3 gamma2 satisfies M == 2p^3 S (mod 2q), S = -T^2 + T - q/4, i.e. M/2 == -p^3 (c^2 - 1 + q)/4 (mod q), nonzero;
      q does not divide c^2 - 1.
 (W5) the mechanism (P): the exact second difference of every cell end at e* +- eta is 0, except at the two ends of the gluing cell,
      where it is != 0 (CONTROL — must fire on every point).
 CONTROLS: (c1) panel-1 UPPER-strip finite points (not in the class) — some must fail (W1) (degenerate), so the check can fire; (c2) the
 congruence of (W4) with the prefix term dropped (S' = -q/4 + T - 1) must fail somewhere; (c3) ell with the REDUCED wrap count (c -> 1 in
 p^) must fail; (c4) = (W5)'s kink at the gluing ends.
Could come out otherwise: a deep CF could put the A-graze after the core (h > 2K+2+2N: no second tight constraint, degenerate), a second
core graze (two tight A's), a p-zero in the core, an over-step cell, or e2 = 0 at some point (the mod-2q argument fails if q | c^2-1).
PRIOR ART: rulings.py --grep tower lift / W-CF / lift irrational -> none; §s984 [TOWER-LIFT] and §s989 [E2-ODD] (the K = -1 case, which
this reproduces with c = 1); §s991 [ROOM1-LIFT] (the parity device mod q); §s1004b (5'') (the census 17/17 this proves); §s665c (the time
law and Ralston's rules on nu = (tau, p^)); §s1004 (3)-(4) (the W/T chain); §s675 (the ladder rungs).
DATA: data/scratch/s1004/step2/lift_strips.json (17 bottom-strip points, all Theorem-L ok, e2 != 0) — reproduced as a subset.
Usage: .venv/bin/python3.13 probes/s1005_strip_lift.py [Qmax]  -> data/s1005_strip_lift.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json, sys, time, re
from fractions import Fraction as Fr
from math import gcd
import lift_check as L
from lift_shapes import shape_of
from panels import nf_walk

OUT = 'data/strip_lift.json'


def cf(x):
    out = []
    while True:
        a = x.numerator // x.denominator; out.append(a); x -= a
        if x == 0: return out
        x = 1 / x


def from_cf(d):
    x = Fr(d[-1])
    for a in reversed(d[:-1]): x = a + 1 / x
    return x


def class_points(K, Qmax):
    """every [W-CF-K] point with q <= Qmax, from the digit rule (n odd, a1 odd, rest even, canonical: last >= 2, a1 >= 3 if n = 1)."""
    c = (K + 2) * (K + 3) - 1
    out = set()
    def rec(digs):
        n = len(digs)
        if n:
            G = 1 / (2 * from_cf([c] + digs))
            if G.denominator > Qmax: return
            if n % 2 == 1 and digs[-1] >= 2 and not (n == 1 and digs[0] < 3): out.add(G)
        if n >= 7: return
        if n == 0: cands = range(1, 4 * Qmax, 2)
        else: cands = range(2, 4 * Qmax, 2)
        for a in cands:
            G = 1 / (2 * from_cf([c] + digs + [a]))
            if G.denominator > 4 * Qmax and a > 4: break
            rec(digs + [a])
    rec([])
    return sorted(g for g in out if g.denominator <= Qmax)


def chain(theta):
    """Ralston W/T chain of theta (§s1004 (4)); returns ops top->terminal, or None if not a class point (must end at W, y = 3)."""
    ops, lab = [], 'W'
    while True:
        y = 1 / theta
        if y == 3 and lab == 'W': return ops
        if y > 3: ops.append(('R2', lab)); theta = theta / (1 - 2 * theta)
        elif 1 < y < 2: ops.append(('D', lab)); theta = 1 - theta; lab = 'T' if lab == 'W' else 'W'
        else: return None


def apply(ops, v):
    """M v: the terminal vector carried UP the chain (terminal-first)."""
    x, y = v
    for op, _ in reversed(ops):
        x, y = (x + 2 * y, y) if op == 'R2' else (x, x - y)
    return x, y


def states(ops):
    """(label, (X, Y)) at every level, terminal upward, for the invariant X = 1 => Y = 1 at W."""
    x, y, lab, out = 1, 1, 'W', [('W', (1, 1))]
    for op, lab_above in reversed(ops):
        x, y = (x + 2 * y, y) if op == 'R2' else (x, x - y)
        out.append((lab_above, (x, y)))
    return out


def ks(D):
    k0 = k1 = k2 = 0; out = []
    for sg, dl in D:
        k0, k1, k2 = 1 - k0 - sg, -k1 + sg, -k2 - 2 * sg * dl
        out.append((sg, dl, k1, k2))
    return out


def f(x): return x * (x * x + 2) / 3


def e2_closed(D, e, K, h, eps):
    """Theorem L's e2 for the pair {p_{K+1} = 0, t_h = eps}: e2 = -gamma2/gamma', gamma2 = sum_{K+2<=mu<h} (-1)^mu f(x_mu)
    + (-1)^h (f(x_h) - eps x_h^2)/2, gamma' = (K+1)(K+2) + h (derivation in §s1005)."""
    K_ = ks(D)
    xs = [k1 * e + k2 for _, _, k1, k2 in K_]
    g2 = sum((-1) ** mu * f(xs[mu - 1]) for mu in range(K + 2, h)) + (-1) ** h * (f(xs[h - 1]) - eps * xs[h - 1] ** 2) / 2
    gp = (K + 1) * (K + 2) + h
    return -g2 / gp, gp, g2


def ends_second_diff(shape, e, eta):
    out = []
    for tok in shape:
        cons, _ = L.limit_fan(L.expand(tok))
        ivs = [L.interval(cons, e + d) for d in (-eta, 0, eta)]
        if any(iv is None for iv in ivs): out.append(None); continue
        out.append(tuple(ivs[0][i] - 2 * ivs[1][i] + ivs[2][i] for i in (0, 1)))
    return out


def analyse(G, K, sym=False):
    q, p = G.denominator, G.numerator
    c = (K + 2) * (K + 3) - 1; T = (c + 1) // 2; e = 2 * G
    r = dict(G=str(G), K=K, q=q, cf=cf(1 / (2 * G)))
    b = q // 2 - p * c; th0 = Fr(b, p)
    r['nf_finite'] = bool(nf_walk(G, K)[0])
    ops = chain(th0)
    r['chain_ok'] = ops is not None
    if ops is None: return r
    tau, pred = apply(ops, (2, 1)); X, Y = apply(ops, (1, 1))
    r['pb_match'] = apply(ops, (3, 1)) == (p, b)
    r['inv'] = all(not (lab == 'W' and xy[0] == 1) or xy[1] == 1 for lab, xy in states(ops))
    phat = pred + c * (tau - 1); N = phat
    opened, fans, shape = shape_of(G)
    r['finite'] = opened == 0
    chk = L.check(str(G), shape, e)
    r['L_ok'] = bool(chk['ok'])
    if not chk['ok']: r['why'] = str(chk.get('why') or chk.get('degenerate'))[:200]; return r
    gf = chk['glue_fan'][0]
    # the lowest climbing cell: the fan whose lower end is s_K (shape is top -> bottom)
    sK = (K + 1) * (K + 2) * e
    lows = [Fr(x['lo']) for x in chk['ends']]
    r['glue_is_lowest_climb'] = lows[gf] == sK and gf == len(shape) - (K + 2)
    tl = chk['ends'][gf]['tight_lo']
    h = int(re.findall(r'\d+', tl[1])[0]) if len(tl) == 2 else None
    r['pair_ok'] = len(tl) == 2 and tl[0] == 'dir%d' % (K + 2) and tl[1].startswith('t') and h == q // 2 - (K + 1) * (K + 2)
    r['gprime_ok'] = abs(Fr(chk['gprime'])) == Fr(q, 2)
    # (W2) in range; word structure; ell
    r['in_range'] = all(dl <= 0 for tok in shape for _, dl in L.expand(tok))
    D = L.expand(shape[gf]); W = ks(D); ell = len(D)
    pre = all(W[nu - 1][3] == 0 and W[nu - 1][2] == (-1) ** (nu + 1) * min(nu, 2 * K + 4 - nu) for nu in range(1, 2 * K + 3))
    core = all(W[nu - 1][0] == 1 and W[nu - 1][2] == (nu % 2) for nu in range(2 * K + 4, 2 * K + 4 + 2 * N))
    core = core and W[2 * K + 2][2] == 1
    suf = all(W[nu - 1][3] == 0 for nu in range(2 * K + 4 + 2 * N, ell + 1))
    r['word_ok'] = pre and core and suf
    r['ell'] = ell; r['ell_pred'] = 2 * phat + 4 * K + 6; r['ell_ok'] = ell == r['ell_pred']
    r['ell_reduced_ctrl'] = ell == 2 * (pred + (tau - 1)) + 4 * K + 6        # (c3) must be False
    # (W3)
    r['bounds_ok'] = (h is not None and h <= 2 * K + 2 + 2 * N < h + q and T + N < q and h >= 2 * K + 4)
    r['tight_iff_X1'] = ((h == 2 * K + 2 + 2 * N) == (X == 1))
    r['X'], r['Y'] = X, Y
    # (W4)
    eps = -1 if tl[1].endswith('>-1') else 1
    e2, gp, g2 = e2_closed(D, e, K, h, eps)
    r['e2'] = str(e2); r['e2_nonzero'] = e2 != 0
    M = 6 * Fr(q, 2) ** 3 * g2; assert M.denominator == 1; M = int(M)
    S = -T * T + T - q // 4
    r['cong_2q'] = (M - 2 * p ** 3 * S) % (2 * q) == 0
    r['cong_q'] = (M // 2 + p ** 3 * (c * c - 1 + q) // 4) % q == 0 and (c * c - 1 + q) % (4 * q) != 0
    r['q_ndiv'] = (c * c - 1) % q != 0
    S2 = -q // 4 + T - 1
    r['ctrl_noprefix'] = (M - 2 * p ** 3 * S2) % (2 * q) == 0              # (c2) must fail somewhere
    if sym:
        so = L.second_order(shape, e)
        r['e2_sympy_ok'] = Fr(so['e2']) == e2
    # (W5)
    eta = Fr(1, 10 ** 6 * q ** 3)
    sd = ends_second_diff(shape, e, eta)
    sd2 = ends_second_diff(shape, e, eta / 7)
    ok = True
    for i, (a, a2) in enumerate(zip(sd, sd2)):
        if a is None: ok = False; continue
        lo0, hi0 = a
        if i == gf: ok &= lo0 != 0 and hi0 != 0 and a2[0] != 0 and a2[1] != 0
        else: ok &= lo0 == 0 and hi0 == 0 and a2 == (0, 0)
    r['P_ok'] = ok
    return r


KEYS = ['nf_finite', 'chain_ok', 'pb_match', 'inv', 'finite', 'L_ok', 'glue_is_lowest_climb', 'pair_ok', 'gprime_ok', 'in_range',
        'word_ok', 'ell_ok', 'bounds_ok', 'tight_iff_X1', 'e2_nonzero', 'cong_2q', 'cong_q', 'q_ndiv', 'P_ok']


def main(Qmax=1200):
    t0 = time.time(); rows = []
    for K in range(0, 6):
        pts = class_points(K, Qmax)
        for G in pts:
            rows.append(analyse(G, K, sym=G.denominator <= 110))
        print('K=%d: %d class points (q <= %d)' % (K, len(pts), Qmax), flush=True)
    tot = {k: sum(1 for r in rows if r.get(k) is True) for k in KEYS}
    n = len(rows)
    print('points', n, '| q max', max(r['q'] for r in rows))
    for k in KEYS: print('  %-20s %d/%d' % (k, tot[k], n))
    sy = [r for r in rows if 'e2_sympy_ok' in r]
    print('  e2 = sympy second_order: %d/%d' % (sum(r['e2_sympy_ok'] for r in sy), len(sy)))
    print('  tight cases (h = last even core hit):', sum(1 for r in rows if r.get('X') == 1), '| e2 sign +:', sum(1 for r in rows if r.get('e2') and Fr(r['e2']) > 0))
    print('  CONTROL c2 (prefix term dropped) holds on %d/%d (must be < n)' % (sum(1 for r in rows if r.get('ctrl_noprefix')), n))
    print('  CONTROL c3 (reduced wraps) ell matches on %d/%d (must be < n)' % (sum(1 for r in rows if r.get('ell_reduced_ctrl')), n))
    # (c1) panel-1 upper strip finite points
    c1 = []
    for row in json.load(open('data/lift_strips.json')):
        K_, strip, Gs, v = row
        if strip == 'upper':
            G = Fr(Gs); op, fans, sh = shape_of(G); ck = L.check(Gs, sh, 2 * G)
            c1.append(dict(G=Gs, L_ok=bool(ck['ok'])))
    print('  CONTROL c1 upper strip K=1: L_ok %d/%d (must be < all)' % (sum(x['L_ok'] for x in c1), len(c1)))
    bad = [r for r in rows if not all(r.get(k) for k in KEYS)]
    print('  failures:', len(bad), [(r['G'], [k for k in KEYS if not r.get(k)]) for r in bad[:10]])
    json.dump(dict(Qmax=Qmax, totals=tot, n=n, rows=rows, control_c1=c1, sec=round(time.time() - t0, 1)), open(OUT, 'w'), indent=0)
    print('wrote', OUT, '%.0f s' % (time.time() - t0))


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1200)
