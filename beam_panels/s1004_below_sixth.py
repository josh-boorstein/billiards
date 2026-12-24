"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1004_below_sixth.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1004 — keeper: `s989-d`, T_G's in-range class on (1/12, 1/6) (tau in (1/2, 1)). general_triangles.md §s1004.

OBJECT.  The two-room walk of [TG-TWOROOM] (probes/s990_two_room.py `walk`/`cells`), re-derived for G in (1/12, 1/6) in §s1004 (1):
  room 1 (T_{3G}'s first pair, 3G < 1/2, §s664 (6)↓s671) in z' = n' + x', two-step z' -> z' - 6G + 2[x' < 3G]; at n' = 0:
  x' <= 1/2 - 2G FOLD | (1/2 - 2G, 3G) continue (up) | [3G, 4G) DOOR | [4G, 1/2 + 2G] FOLD | > 1/2 + 2G CLIMB;
  room 0 (T_G's first pair): door entry at n = 1, exit at the first n = 0 in [1 - G, 1), re-entry z' = x - 3G.
NORMAL FORM (§s1004 (2)).  At height 0 of room 1 both excursions (room-1 up-excursion from [1/2 - 2G, 3G), door from [3G, 4G)) land
  in [1 - 4G, 1), and in u := 1 - (landing) they are ONE involution Phi of [0, 4G]:
    on [0, 3G]:  t1 = 1 - u/(3G), A(th1) cell reflection, th1 = {1/(6G)};   on [3G, 4G]:  r = (4G - u)/G, A(th0) cell reflection, th0 = {1/(2G)}.
  Walk: launch u in I0 = (1/2 - 2G, min(4G, 1 - 4G)); v = Phi(u): v < 1/2 - 2G CLIMB, v in [1/2 - 2G, 1 - 4G] FOLD,
  v in (1 - 4G, 4G] -> u = rho(v) = 1 - v, repeat.  (A two-involution ping-pong; rho is ONE global reflection.)
THEOREMS (hand, §s1004 (3)-(5); rational G = p/q):
  [W-CF]   G in (1/12, 1/10): in-range finite <=> W(th0) = [0, 1 - th0] is a union of closed A(th0)-cells
           <=> 1/(2G) = [5; a1, ..., an] with n odd, a1 odd, a2..an even (a1 >= 3 if n = 1).
  [AK-PAR] th = c/D lowest terms: every closed cell of A(th) holds an even number of 1/D-atoms; there is an open cell iff D is odd,
           and then exactly one, of one atom; for th < 1/2 it lies in [1 - 2th, 1] (the Ralston rungs all have width 2th).
  [SIXTH-EMPTY] G in (1/10, 1/6): never in-range finite.  q odd or q = 2 (mod 4): the launch window holds an ODD number of atoms
           (unit 1/(2q) resp. 1/q), and path reversal makes launch -> landing an orientation-reversing involution of them whose fixed
           atom would centre a Phi-cell (odd count, against [AK-PAR]) or rho (1/2 is not an atom centre).  q = 0 (mod 4): on
           (1/10, 1/8] the door's open atom lies in I0; on (1/8, 1/6) the segment end e1 = 2/3 - th1 sits at an ODD atom (or off the
           lattice) below A(th1)'s open atom, so a closed cell straddles it and part of the launch climbs at the first step.

PRE-REGISTERED (s1004, written before this file was run; the scratch nf.py / caseA.py runs had been read):
  (K1) normal form vs the two-room walk POINTWISE at random rational (G, s), G in (1/12, 1/6), s in (4G, 1): outcome equal, 0 bad.
  (K2) finite sets: normal form == s990 `cells` at every coprime G in (1/12, 1/6), q <= Q2.
  (K3) [W-CF]: nf finite == W-union test == CF rule at every coprime G in (1/12, 1/10), q <= Q3; finite points exist; all have 4 | q.
  (K4) [AK-PAR] for every c/D, D <= D4: closed cells even, open iff D odd, one atom, location for th < 1/2.
  (K5) [SIXTH-EMPTY]: at every coprime G in (1/10, 1/6), q <= Q3: nf not finite, AND the named reason's own inputs hold:
       odd-count branch: launch atom count odd; q = 0 (4), G <= 1/8: an open Phi-cell inside I0; G > 1/8: e1 interior to a CLOSED
       A(th1)-cell and A(th1)'s open atom above e1, and nf has a first-step climb.
  CONTROLS (must fire): (c1) K3's rule with the digit-parity clause dropped disagrees; (c2) K1 with Phi's room-1 orientation reversed
       (t1 = u/(3G)) disagrees; (c3) on (1/12, 1/10) at 4 | q the launch count is EVEN and finite points exist there (the parity
       test is not vacuous: it does not by itself kill 4 | q); (c4) K4 with 'open iff D odd' swapped fails.
PRIOR ART: §s990 (1) [TG-TWOROOM] (derivation re-run below 1/6); §s992 (1) [DOOR-PP] (psi = A(th0) cell reflection; scoped to
  (1/6, 1/4)); cf_width_laws §s664 (5) (Ralston rules), (6)↓s671 (first-pair walk, every G < 1/2), §s665 (2) (W(th) covariance:
  the W / top-segment chain of [W-CF] is 𝓛⁰ / 𝓤 of that lemma); [TG-PARITY] §s870 (0') and [H-PARITY] §s1002 (2) (path reversal +
  even cells; here on the normal form); §s1003b (census, EMPTY measured).  rulings.py --grep below 1/6 / 1/12, 1/10 / leg window /
  union of cells / top segment / open atom / cycle lemma -> other objects only ([CPRIME-024]'s drifting atom is T_G's).
DATA: data_index.py --grep tworoom -> none; parity -> other objects.  Reference census data/scratch/s1003/fl/tworoom_12_6_Q400.json.
Usage: probes/s1004_below_sixth.py [Q2 Q3 D4]  -> data/s1004_below_sixth.json
"""
import sys, os, json, math, random
import _setup  # noqa: F401,E402  (deposit: replaces the research sys.path line)
from fractions import Fraction as Fr
from collections import Counter
from s990_two_room import ak_cells, cells, walk as tr_walk

H = Fr(1, 2)
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 's1004_below_sixth.json')


def cf(x):
    out = []
    while True:
        a = math.floor(x); out.append(a); x -= a
        if x == 0: return out
        x = 1 / x


def akc(th):
    return [(Fr(0), Fr(1), 'open')] if th == 0 else ak_cells(th)


def phi_cells(G, flip1=False):
    """Phi's cells on [0, 4G] as (lo, hi, kind, room); reflection about the cell centre."""
    th1, th0 = (1 / (6 * G)) % 1, (1 / (2 * G)) % 1
    out = []
    for a, b, k in akc(th1):
        out.append((3 * G * a, 3 * G * b, k, 1) if flip1 else (3 * G * (1 - b), 3 * G * (1 - a), k, 1))
    for a, b, k in akc(th0):
        out.append((4 * G - G * b, 4 * G - G * a, k, 0))
    return sorted(out)


def nf_point(G, u, cap=10 ** 5, flip1=False):
    pc = phi_cells(G, flip1)
    for _ in range(cap):
        c = next((c for c in pc if c[0] < u < c[1]), None)
        if c is None: return 'edge'
        if c[2] == 'open': return 'open'
        v = c[0] + c[1] - u
        if v < H - 2 * G: return 'climb'
        if v <= 1 - 4 * G: return 'fold'
        u = 1 - v
    return 'cap'


def nf_walk(G, cap=None):
    """exact interval propagation of the normal form; (finite?, pieces (outcome, lo, hi, n_steps))."""
    cap = cap or 4 * G.denominator + 20
    pc = phi_cells(G)
    lo0, hi0 = H - 2 * G, min(4 * G, 1 - 4 * G)
    todo, res = ([(lo0, hi0, 0)] if hi0 > lo0 else []), []
    while todo:
        lo, hi, n = todo.pop()
        if n > cap: res.append(('cap', lo, hi, n)); continue
        for a, b, k, _ in pc:
            l, h = max(lo, a), min(hi, b)
            if h <= l: continue
            if k == 'open': res.append(('open', l, h, n)); continue
            l2, h2 = a + b - h, a + b - l
            for zl, zh, o in ((Fr(-1), H - 2 * G, 'climb'), (H - 2 * G, 1 - 4 * G, 'fold'), (1 - 4 * G, 4 * G, 'cont')):
                L, R = max(l2, zl), min(h2, zh)
                if R <= L: continue
                if o == 'cont': todo.append((1 - R, 1 - L, n + 1))
                else: res.append((o, L, R, n + 1))
    return all(r[0] == 'fold' for r in res), res


def w_union(th):
    m = 1 - th
    return all(not (a < m < b) for a, b, k in akc(th)) and all(k != 'open' for a, b, k in akc(th) if a < m)


def w_rule(th, drop_parity=False):
    c = cf(th)[1:]; n = len(c)
    if drop_parity: return n % 2 == 1
    return n % 2 == 1 and c[0] % 2 == 1 and (n > 1 or c[0] >= 3) and all(a % 2 == 0 for a in c[1:])


def coprime(Q, lo, hi):
    for q in range(2, Q + 1):
        for p in range(int(lo * q), int(hi * q) + 2):
            G = Fr(p, q)
            if math.gcd(p, q) == 1 and lo < G < hi: yield G


def k1(n=600, seed=1004, flip1=False):
    R = random.Random(seed); tab = Counter()
    for _ in range(n):
        while True:
            q = R.randint(30, 400); p = R.randint(q // 12, q // 6 + 1); G = Fr(p, q)
            if Fr(1, 12) < G < Fr(1, 6): break
        s = 4 * G + (1 - 4 * G) * Fr(R.randint(1, 10 ** 6 - 1), 10 ** 6)
        a = tr_walk(G, s, 10 ** 5)
        b = nf_point(G, s / 2 + H - 4 * G, flip1=flip1)   # launch: room 1 at z' = s/2 + 1/2 - 4G, n' = 0
        if b == 'edge': continue
        tab[(a, b)] += 1
    return dict(table={'%s|%s' % k: v for k, v in tab.items()},
                bad=sum(v for (a, b), v in tab.items() if a != b and 'cap' not in (a, b)))


def k2(Q):
    mine, ref, n = set(), set(), 0
    for G in coprime(Q, Fr(1, 12), Fr(1, 6)):
        n += 1
        if nf_walk(G)[0]: mine.add(G)
        if all(c[2] == 'fold' for c in cells(G)): ref.add(G)
    return dict(tested=n, nf=len(mine), tworoom=len(ref), only_nf=sorted(map(str, mine - ref)), only_ref=sorted(map(str, ref - mine)))


def k3(Q):
    bad, ctrl, fin, not4, n = [], 0, 0, 0, 0
    for G in coprime(Q, Fr(1, 12), Fr(1, 10)):
        n += 1; th0 = 1 / (2 * G) - 5
        f = nf_walk(G)[0]; fin += f
        if not (f == w_union(th0) == w_rule(th0)): bad.append(str(G))
        ctrl += f != w_rule(th0, True)
        if f and G.denominator % 4: not4 += 1
    return dict(tested=n, finite=fin, bad=bad, finite_not_4q=not4, control_c1_mismatch=ctrl)


def k4(D, swap=False):
    bad = []
    for d in range(1, D + 1):
        for c in range(0, d):
            if math.gcd(c, d) != 1: continue
            th = Fr(c, d); cs = akc(th)
            op = [(a, b) for a, b, k in cs if k == 'open']
            ok = all(((b - a) * d) % 2 == 0 for a, b, k in cs if k != 'open')
            want_open = (d % 2 == 1) != swap
            ok &= (len(op) == 1) if want_open else (len(op) == 0)
            ok &= all((b - a) * d == 1 for a, b in op)
            if 0 < th < H: ok &= all(a >= 1 - 2 * th for a, b in op)
            if not ok: bad.append(str(th))
    return bad


def k5(Q):
    reasons, bad, n = Counter(), [], 0
    c3 = Counter()
    for G in coprime(Q, Fr(1, 12), Fr(1, 6)):
        p, q = G.numerator, G.denominator
        f, res = nf_walk(G)
        lo0, hi0 = H - 2 * G, min(4 * G, 1 - 4 * G)
        unit = Fr(1, q) if q % 2 == 0 else Fr(1, 2 * q)
        cnt = (hi0 - lo0) / unit
        if G < Fr(1, 10):                       # control c3: band A at 4 | q
            if q % 4 == 0: c3['even_count' if cnt.denominator == 1 and cnt % 2 == 0 else 'odd_count'] += 1; c3['finite'] += f
            continue
        n += 1
        if f: bad.append((str(G), 'FINITE')); continue
        if q % 4:
            r = 'odd-count'; ok = cnt.denominator == 1 and cnt % 2 == 1
        elif G <= Fr(1, 8):
            r = 'door-open-in-I0'
            ok = any(k == 'open' and lo0 <= a and b <= hi0 for a, b, k, rm in phi_cells(G))
        else:
            r = 'e1-climb'
            th1 = 1 / (6 * G) - 1; e1 = Fr(2, 3) - th1; cs = akc(th1)
            cell = [(a, b, k) for a, b, k in cs if a < e1 < b]
            op = [(a, b) for a, b, k in cs if k == 'open']
            ok = len(cell) == 1 and cell[0][2] != 'open' and all(a > e1 for a, b in op)
            ok &= any(x[0] == 'climb' and x[3] == 1 for x in res)
        reasons[r] += 1
        if not ok: bad.append((str(G), r))
    return dict(tested=n, reasons=dict(reasons), bad=bad, control_c3_bandA_4q=dict(c3))


if __name__ == '__main__':
    Q2, Q3, D4 = (int(a) for a in (sys.argv[1:4] if len(sys.argv) > 3 else (240, 600, 80)))
    out = {}
    out['K1'] = k1(); print('K1', out['K1'], flush=True)
    out['c2'] = k1(n=300, seed=7, flip1=True); print('c2', out['c2'], flush=True)
    out['K2'] = k2(Q2); print('K2', {k: v for k, v in out['K2'].items()}, flush=True)
    out['K3'] = k3(Q3); print('K3', out['K3'], flush=True)
    out['K4'] = k4(D4); out['c4'] = len(k4(D4, swap=True)); print('K4 bad', out['K4'], 'c4 fails', out['c4'], flush=True)
    out['K5'] = k5(Q3); print('K5', out['K5'], flush=True)
    ok = (out['K1']['bad'] == 0 and out['c2']['bad'] > 0 and not out['K2']['only_nf'] and not out['K2']['only_ref']
          and not out['K3']['bad'] and out['K3']['finite'] > 0 and out['K3']['finite_not_4q'] == 0 and out['K3']['control_c1_mismatch'] > 0
          and not out['K4'] and out['c4'] > 0 and not out['K5']['bad']
          and out['K5']['control_c3_bandA_4q'].get('even_count', 0) > 0 and out['K5']['control_c3_bandA_4q'].get('finite', 0) > 0)
    out['ALL_OK'] = ok; print('ALL_OK', ok)
    json.dump(out, open(OUT, 'w'), indent=1, default=str)
