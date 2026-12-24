"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1004b_panels.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1004b — keeper: `s989-d` step 2 FIRST LOOK — the ladder panels K >= 1 below 1/12. general_triangles.md §s1004b.

OBJECTS.  T_G (probes/s990_two_room.T, exact).  Panel K: G in (1/(2(K+2)(K+3)), 1/(2(K+1)(K+2))) (§s675's ladder count K(G) = K).
  ROOM WALK (rooms 0..M; §s1004b (1)): room m = [TG-PAIRS]' pair (m, m+1), z = n + x = Gamma~ + 1/2 - G_m (G_m = (2m+1)G), two-step
  z -> z - 2G_m + 2[x < G_m]; down test (n <= 0) n + x <= 1/2 - (m+1)G (room 1: fold iff Gamma = n + x - 1/2 + 2G > -1/2); up test (n = 0)
  x > 1/2 + (m+1)G -> room m+1 at virtual z = x - G_{m+1}; a down exit enters room m-1 through w = Gamma + 1/2 + mG (virtual
  x0 - n0 = w, then room m-1's two-step).  Climb from room M = 'climb' (level M + 2).
  [NF-K] (§s1004b (2)): top room K+1; Phi on [0, B], B = (K+2)^2 G, in blocks [S_j, S_j + G_j] (S_j = sum_{i>j} G_i, j = K+1..0), chart
  t_j = 1 - (u - S_j)/G_j, A({1/(2G_j)}); launch (s > 2(K+1)(K+2)G) at u = s/2 + 1/2 - B, window I0 = (1/2 - (K+2)G, min(B, 1 - B));
  v = Phi(u): v < 1/2 - (K+2)G climb, v in [1/2 - (K+2)G, 1 - B] fold, else u = 1 - v.  K = 0 is [NF-SIXTH] (§s1004 (2)).
PRE-REGISTERED (s1004, after the scratch runs data/scratch/s1004/step2/ had been read — so these are REPRODUCTIONS with controls):
  (R1) room walk (M = K+1) vs exact T_G pointwise, random rational (G, s), panels K = 0..3 (K = 0 on (1/12, 1/4)): 0 bad.
  (R2) [NF-K] vs the room walk pointwise, K = 0..3, s above the ladder: 0 bad.  CONTROL c1: block order reversed (room 0 block at u = 0).
  (R3) [W-CF]_K on the bottom strip (1/(2(K+2)(K+3)), 1/(2(K^2+5K+5))], K = 1..3: nf finite <=> 1/(2G) = [(K+2)(K+3) - 1; a1..an],
       n odd, a1 odd, a2..an even (a1 >= 3 if n = 1).  0 mismatches; finite points exist.  CONTROL c2: digit parity dropped.
  (R4) in-range 4 | q: every [NF-K]-finite point, panels K = 1, 2, has 4 | q; the launch atom count is odd at every q = 2 (mod 4) and odd q.
  (R5) K = 1: no [NF-1]-finite point in (1/22, 1/18].
  (R6) K = 1, q <= 240: [NF-1]-finite set is contained in the all-level census data/scratch/s1004/step2/panel1_Q240.json (s979 split_fans).
PRIOR ART: §s1004 (1)-(5) (K = 0); cf_width_laws §s669b [TG-PAIRS] (pairs, shifted tests), §s664 (6)↓s671 (pair walk, every G < 1/2), §s675
  (the ladder; K(G)); §s1003b (first look).  rulings.py --grep ladder panel / dense corner / top room / transit room -> nothing on this object.
DATA: data_index.py --grep panel -> none; census files above (scratch).
Usage: probes/s1004b_panels.py  -> data/s1004b_panels.json
"""
import sys, os, json, math, random
import _setup  # noqa: F401,E402  (deposit: replaces the research sys.path line)
from fractions import Fraction as Fr
from collections import Counter
from s990_two_room import T, ak_cells
from s1004_below_sixth import cf, w_rule

H = Fr(1, 2)
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
OUT = os.path.join(ROOT, 'data', 's1004b_panels.json')


def akc(th):
    return [(Fr(0), Fr(1), 'open')] if th == 0 else ak_cells(th)


def tg(G, s, M, cap=20000):
    m, g = 0, s / 2
    for _ in range(cap):
        m, g = T(G, m, g)
        if abs(m) >= M + 2: return 'climb'
        if abs(m) == 1 and m == -(1 if g > 0 else -1) and abs(g) < H: return 'fold'
    return 'cap'


def rooms(G, s, M, cap=20000):
    room, z = 0, s / 2 + H - G
    for _ in range(cap):
        n = math.floor(z); x = z - n
        if room == 0:
            if n == 0 and x >= G:
                if x <= H + G: return 'fold'
                if M == 0: return 'climb'
                room, z = 1, x - 3 * G; continue
            z = z - 2 * G + (2 if x < G else 0); continue
        if n <= 0 and n + x <= H - (room + 1) * G:
            gam = n + x - H + (room + 1) * G
            if room == 1 and gam > -H: return 'fold'
            w = gam + H + room * G; n0 = -math.floor(w); x0 = w + n0; Gp = (2 * room - 1) * G
            room, z = room - 1, n0 + x0 - 2 * Gp + (2 if x0 < Gp else 0); continue
        if n == 0 and x > H + (room + 1) * G:
            if room == M: return 'climb'
            room, z = room + 1, x - (2 * room + 3) * G; continue
        Gm = (2 * room + 1) * G
        z = z - 2 * Gm + (2 if x < Gm else 0)
    return 'cap'


def phi_cells(G, K, reverse=False):
    out, S = [], Fr(0)
    order = range(K + 1, -1, -1) if not reverse else range(0, K + 2)
    for j in order:
        Gj = (2 * j + 1) * G; th = (1 / (2 * Gj)) % 1
        for a, b, k in akc(th): out.append((S + Gj * (1 - b), S + Gj * (1 - a), k, j))
        S += Gj
    return sorted(out), S


def nf_point(G, K, u, cap=10 ** 5, reverse=False):
    pc, B = phi_cells(G, K, reverse); c1 = H - (K + 2) * G
    for _ in range(cap):
        c = next((c for c in pc if c[0] < u < c[1]), None)
        if c is None: return 'edge'
        if c[2] == 'open': return 'open'
        v = c[0] + c[1] - u
        if v < c1: return 'climb'
        if v <= 1 - B: return 'fold'
        u = 1 - v
    return 'cap'


def nf_walk(G, K, cap=None):
    cap = cap or 4 * G.denominator + 20
    pc, B = phi_cells(G, K); c1 = H - (K + 2) * G
    lo0, hi0 = c1, min(B, 1 - B)
    todo, res = ([(lo0, hi0, 0)] if hi0 > lo0 else []), []
    while todo:
        lo, hi, n = todo.pop()
        if n > cap: res.append(('cap', lo, hi, n)); continue
        for a, b, k, _ in pc:
            l, h = max(lo, a), min(hi, b)
            if h <= l: continue
            if k == 'open': res.append(('open', l, h, n)); continue
            l2, h2 = a + b - h, a + b - l
            for zl, zh, o in ((Fr(-1), c1, 'climb'), (c1, 1 - B, 'fold'), (1 - B, B, 'cont')):
                L, R = max(l2, zl), min(h2, zh)
                if R <= L: continue
                if o == 'cont': todo.append((1 - R, 1 - L, n + 1))
                else: res.append((o, L, R, n + 1))
    return all(r[0] == 'fold' for r in res), res


def panel(K):
    return (Fr(1, 12), Fr(1, 4)) if K == 0 else (Fr(1, 2 * (K + 2) * (K + 3)), Fr(1, 2 * (K + 1) * (K + 2)))


def rand_G(R, lo, hi):
    while True:
        q = R.randint(40, 400); p = R.randint(int(lo * q), int(hi * q) + 1); G = Fr(p, q)
        if lo < G < hi: return G


def coprime(Q, lo, hi):
    for q in range(2, Q + 1):
        for p in range(int(lo * q), int(hi * q) + 2):
            G = Fr(p, q)
            if math.gcd(p, q) == 1 and lo < G < hi: yield G


def r1(n=400):
    out = {}
    for K in range(4):
        R = random.Random(100 + K); lo, hi = panel(K); tab = Counter()
        for _ in range(n):
            G = rand_G(R, lo, hi); s = Fr(R.randint(1, 10 ** 6 - 1), 10 ** 6)
            tab[(rooms(G, s, K + 1), tg(G, s, K + 1))] += 1
        out[K] = dict(table={'%s|%s' % k: v for k, v in tab.items()}, bad=sum(v for (a, b), v in tab.items() if a != b and 'cap' not in (a, b)))
    return out


def r2(n=400, reverse=False):
    out = {}
    for K in range(4):
        R = random.Random(200 + K); lo, hi = panel(K)
        if K == 0: hi = Fr(1, 6)
        tab = Counter(); L = 2 * (K + 1) * (K + 2)
        for _ in range(n):
            G = rand_G(R, lo, hi)
            s = L * G + (1 - L * G) * Fr(R.randint(1, 10 ** 6 - 1), 10 ** 6)
            b = nf_point(G, K, s / 2 + H - (K + 2) ** 2 * G, reverse=reverse)
            if b == 'edge': continue
            tab[(rooms(G, s, K + 1), b)] += 1
        out[K] = dict(table={'%s|%s' % k: v for k, v in tab.items()},
                      bad=sum(v for (a, b), v in tab.items() if a != b and 'cap' not in (a, b) and not (a == 'cap' and b == 'open')))
    return out


def r3(Qs=((1, 600), (2, 600), (3, 700)), drop=False):
    out = {}
    for K, Q in Qs:
        lo, hi = Fr(1, 2 * (K + 2) * (K + 3)), Fr(1, 2 * (K * K + 5 * K + 5))
        n = bad = fin = 0
        for G in coprime(Q, lo, hi):
            n += 1; f = nf_walk(G, K)[0]; fin += f
            bad += f != w_rule(1 / (2 * G) - (K * K + 5 * K + 5), drop)
        out[K] = dict(tested=n, finite=fin, mismatch=bad)
    return out


def r4(Q=400):
    out = {}
    for K in (1, 2):
        lo, hi = panel(K); c = Counter(); oddbad = 0
        for G in coprime(Q, lo, hi):
            p, q = G.numerator, G.denominator; B = (K + 2) ** 2 * G
            cnt = (min(B, 1 - B) - (H - (K + 2) * G)) * (q if q % 2 == 0 else 2 * q)
            if q % 4 and not (cnt.denominator == 1 and cnt % 2 == 1): oddbad += 1
            if nf_walk(G, K)[0]: c[q % 4] += 1
        out[K] = dict(finite_by_q_mod4=dict(c), count_parity_bad=oddbad)
    return out


def r5(Q=600):
    return [str(G) for G in coprime(Q, Fr(1, 22), Fr(1, 18) + Fr(1, 10 ** 9)) if G <= Fr(1, 18) and nf_walk(G, 1)[0]]


def r6():
    cen = set(map(Fr, json.load(open(os.path.join(ROOT, 'data/scratch/s1004/step2/panel1_Q240.json')))))
    nf1 = {G for G in coprime(240, *panel(1)) if nf_walk(G, 1)[0]}
    return dict(nf1=sorted(map(str, nf1), key=Fr), census=len(cen), nf1_not_in_census=sorted(map(str, nf1 - cen)),
                census_not_nf1=sorted(map(str, cen - nf1), key=Fr))


if __name__ == '__main__':
    out = {}
    out['R1'] = r1(); print('R1', {k: v['bad'] for k, v in out['R1'].items()}, flush=True)
    out['R2'] = r2(); print('R2', {k: v['bad'] for k, v in out['R2'].items()}, flush=True)
    out['c1'] = r2(n=200, reverse=True); print('c1', {k: v['bad'] for k, v in out['c1'].items()}, flush=True)
    out['R3'] = r3(); print('R3', out['R3'], flush=True)
    out['c2'] = r3(drop=True); print('c2', out['c2'], flush=True)
    out['R4'] = r4(); print('R4', out['R4'], flush=True)
    out['R5'] = r5(); print('R5', out['R5'], flush=True)
    out['R6'] = r6(); print('R6', {k: (v if not isinstance(v, list) or len(v) < 20 else len(v)) for k, v in out['R6'].items()}, flush=True)
    ok = (all(v['bad'] == 0 for v in out['R1'].values()) and all(v['bad'] == 0 for v in out['R2'].values())
          and all(v['bad'] > 0 for k, v in out['c1'].items() if k >= 1)
          and all(v['mismatch'] == 0 and v['finite'] > 0 for v in out['R3'].values()) and all(v['mismatch'] > 0 for v in out['c2'].values())
          and all(set(v['finite_by_q_mod4']) == {0} and v['count_parity_bad'] == 0 for v in out['R4'].values())
          and not out['R5'] and not out['R6']['nf1_not_in_census'])
    out['ALL_OK'] = ok; print('ALL_OK', ok)
    json.dump(out, open(OUT, 'w'), indent=1, default=str)
