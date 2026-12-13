"""[Deposit] Helper of panels.py and below_sixth.py (T, ak_cells, cells, walk). Paper: "Non-degenerate finite points of a limit map lift to
irrational right triangles with finitely many perpendicular beams" (in preparation). Research name: probes/s990_two_room.py,
copied verbatim except imports (deposit names) and this paragraph; imported only (its main block, a research check with research
paths, is not run).

s990 — queue s989-b: T_G's finite points on (1/6, 1/4) through a TWO-ROOM reduction, and the SINGLE-ROOM class in closed form.

THE REDUCTION (derived in general_triangles.md §s990 (1)). At G in (1/6, 1/4) a leg launch s < 4G folds at once; a climber s >= 4G
alternates between
  room 1 = pair (1,2) = [TG-PAIRS]' copy of T_{3G}'s first pair: in z' = Gamma~ + 1/2 - 3G (Gamma~ at T_{3G}-level 0),
           z' -> z' - 6G + 2[x' < 3G]  (x' = frac z'), and at n' = floor z' = 0 T_G's own tests stop it:
           x' < 1/2 - 2G or x' in (4G, 1/2 + 2G]  FOLD ;  x' > 1/2 + 2G  CLIMB (level 3) ;  x' in [3G, 4G]  DOOR -> room 0 at z = 2 - 5G + x'
  room 0 = T_G's own first pair (§s664 (6) ext. s671): z -> z - 2G + 2[x < G]; stop at n = 0, x >= G: x < G + 1/2 FOLD, else -> room 1 at
           z' = x - 3G.   Launch: room 0 at z = s/2 + 1/2 - G.
  In AK language (§s664 (4), §s665 v-coordinates) room 1 is A(theta), theta = s'/(2 - s'), s' = 12G - 2, started on the MIDDLE THIRD
  M = [(1-th)/3, 2(1-th)/3) of W(theta), with outcome read off g(v) := 2 u_{tau-1}: fold iff g(v) in M, climb iff below, door iff above.
  g is the reflection of v's own cell ([ROT-REFL], §s981), so ALL CLIMBERS FOLD IN ROOM 1 iff M is a union of closed A(theta)-cells or
  sits in one closed cell centred at (1-th)/2. Ralston's chain turns that into the closed form (tau := 1/(12(1/4 - G)) = 1/(1 - s')):
     SINGLE-ROOM  <=>  tau = 1 + 1/(3j) + 4i  or  tau = 2 + 4i  or  tau = 9/2 + 4i   (i >= 0, j >= 1).

CHECKS (each can fail):
  model   two-room outcome vs the EXACT T_G orbit (s663 T, Fractions) at random (G, s): climb <-> level 3 reached, fold <-> fold.
  census  exact interval splitting of the two-room walk over s in [4G, 1): finite-with-levels-<=2 set vs s989's split_fans census
          (data/scratch/s989/below_quarter_Q160.json) at q <= 160.
  ak      room-1 z-walk outcome vs the AK first return from u0 = w0/(2 beta) - theta with cuts (1-th)/6, (1-th)/3 on the last point,
          entries anywhere in the launch + re-entry window; and the door state x' = 1 - 2 beta u_{tau-1}.
  closed  for every coprime G in (1/6,1/4), q <= Qmax: (two-room, no door, finite)  ==  chain criterion  ==  closed form.
  CONTROL ak with the climb cut moved to (1-th)/5 must fail; closed with 'mod 4' replaced by 'mod 2' must fail.
PRIOR ART: general_triangles.md §s989 (2) (first look; named the A(theta) window, ST pullback row k = 1 (3) measured); cf_width_laws.md
§s664 (4)/(6) (pair walk = AK walk, both sides of 1/2), §s665 (window W, exit cut (1-th)/2, Ralston covariance), §s669b [TG-PAIRS],
§s675 (2); §s981 [ROT-REFL] (cells are reflection-invariant). rulings.py --grep two-room / middle third / door / pair (1,2) / single-room
/ involution / below 1/4 -> nothing on this object ([WFLOOR-178/179] = another involution; §s682's door = finite-a1 rooms). Closed form
grepped (12(1/4, 1/(12(¼) -> none.
DATA: data_index.py --grep tworoom -> none; s989 census used as the control set.
Usage: probes/s990_two_room.py [model|census|ak|closed Qmax|all]  -> data/scratch/s990/s990_two_room_<check>.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json, math, random, sys
from fractions import Fraction as Fr
from collections import Counter

H = Fr(1, 2)
OUT = 'data/scratch/s990/s990_two_room_%s.json'


def T(G, m, g):
    mp = m + (1 if g > 0 else -1)
    c = mp * G + math.floor(g - mp * G + H)
    return mp, g - 2 * c


def tg_outcome(G, s, cap):
    m, g, mx = 0, s / 2, 0
    for k in range(cap):
        m, g = T(G, m, g)
        mx = max(mx, abs(m))
        if mx >= 3: return 'climb'
        if abs(m) == 1 and m == -(1 if g > 0 else -1) and abs(g) < H: return 'fold'
    return 'cap'


def walk(G, s, cap):
    room, z = 0, s / 2 + H - G
    for _ in range(cap):
        n = math.floor(z); x = z - n
        if room == 0:
            if n == 0 and x >= G:
                if x < G + H: return 'fold'
                room, z = 1, x - 3 * G; continue
            z = z - 2 * G + (2 if x < G else 0)
        else:
            if n == 0:
                if x < H - 2 * G or (4 * G < x <= H + 2 * G): return 'fold'
                if x > H + 2 * G: return 'climb'
                if x >= 3 * G: room, z = 0, 2 - 5 * G + x; continue
            z = z - 6 * G + (2 if x < 3 * G else 0)
    return 'cap'


def cells(G, capf=40):
    """exact interval splitting of the two-room walk; pieces (lo, hi, outcome, steps, ndoor)."""
    cap = capf * G.denominator + 50
    stack, out = [(4 * G, Fr(1), 0, H - G, 0, 0)], []
    while stack:
        lo, hi, room, c, st, nd = stack.pop()
        if st > cap: out.append((lo, hi, 'cap', st, nd)); continue
        za, zb = lo / 2 + c, hi / 2 + c
        n = math.floor(za)
        bds = ([G, G + H] if n == 0 else [G]) if room == 0 else ([H - 2 * G, 3 * G, 4 * G, H + 2 * G] if n == 0 else [3 * G])
        cut = next((t for t in sorted(set([Fr(n + 1)] + [n + b for b in bds])) if za < t < zb), None)
        if cut is not None:
            sc = 2 * (cut - c); stack += [(lo, sc, room, c, st, nd), (sc, hi, room, c, st, nd)]; continue
        x = (za + zb) / 2 - n
        if room == 0:
            if n == 0 and x >= G:
                if x < G + H: out.append((lo, hi, 'fold', st, nd))
                else: stack.append((lo, hi, 1, c - n - 3 * G, st, nd))
                continue
            stack.append((lo, hi, 0, c - 2 * G + (2 if x < G else 0), st + 1, nd))
        else:
            if n == 0:
                if x < H - 2 * G or 4 * G < x <= H + 2 * G: out.append((lo, hi, 'fold', st, nd)); continue
                if x > H + 2 * G: out.append((lo, hi, 'climb', st, nd)); continue
                if x >= 3 * G: stack.append((lo, hi, 0, c + 2 - 5 * G, st, nd + 1)); continue
            stack.append((lo, hi, 1, c - 6 * G + (2 if x < 3 * G else 0), st + 1, nd))
    return out


def ak_cells(th):
    """A(theta)'s cell list in v from Ralston's rules: (R2) rung [0,2th) + h(cells(th' mod 1)), (D) reflection; 'open' at th = 0."""
    if th == 0: return [(Fr(0), Fr(1), 'open')]
    if th == H: return [(Fr(0), Fr(1), 'c')]
    if th > H: return sorted((1 - b, 1 - a, k) for a, b, k in ak_cells(1 - th))
    tp = th / (1 - 2 * th); tp -= int(tp)
    return [(Fr(0), 2 * th, 'c')] + [(2 * th + (1 - 2 * th) * a, 2 * th + (1 - 2 * th) * b, k) for a, b, k in ak_cells(tp)]


def chain_single(th):
    m1, m2 = (1 - th) / 3, 2 * (1 - th) / 3
    meet = [(a, b, k) for a, b, k in ak_cells(th) if a < m2 and b > m1]
    if any(k == 'open' for *_, k in meet): return False
    if all(a >= m1 and b <= m2 for a, b, _ in meet): return True
    return len(meet) == 1 and meet[0][0] + meet[0][1] == m1 + m2


def closed_single(G, mod=4):
    tau = 1 / (12 * (Fr(1, 4) - G))
    r = tau - mod * math.floor((tau - 1) / mod)          # representative in (1, 1 + mod]
    if r == 2 or (r == Fr(9, 2) and mod == 4): return True
    if r == Fr(1, 2) + mod: return tau >= Fr(9, 2)
    d = r - 1
    return d > 0 and d.numerator == 1 and d.denominator % 3 == 0


def ak_last(th, u0, cap):
    S, u = 1, u0
    for _ in range(cap):
        u = (u + th) % 1 or Fr(1)
        S += 1 if u > H else -1
        if S == 0: return u
    return None


def room1(G, x0, cap):
    z = x0
    for _ in range(cap):
        n = math.floor(z); x = z - n
        if n == 0:
            if x < H - 2 * G or 4 * G < x <= H + 2 * G: return 'fold', x
            if x > H + 2 * G: return 'climb', x
            if x >= 3 * G: return 'door', x
        z = z - 6 * G + (2 if x < 3 * G else 0)
    return 'cap', None


def rand_G(R, qlo, qhi):
    while True:
        q = R.randint(qlo, qhi); p = R.randint(q // 6 + 1, q // 4); G = Fr(p, q)
        if Fr(1, 6) < G < Fr(1, 4): return G


def check_model(n=400, seed=990):
    R = random.Random(seed); tab = Counter()
    for _ in range(n):
        G = rand_G(R, 20, 300); s = Fr(R.randint(0, 10 ** 6), 10 ** 6)
        tab[(walk(G, s, 4000), tg_outcome(G, s, 4000))] += 1
    bad = sum(v for (a, b), v in tab.items() if a != b and 'cap' not in (a, b))
    return dict(table={'%s|%s' % k: v for k, v in tab.items()}, bad=bad)


def finite2(G):
    cs = cells(G)
    return all(o[2] == 'fold' for o in cs), max(o[4] for o in cs)


def check_census(Q=160):
    d = json.load(open('data/scratch/s989/below_quarter_Q160.json'))
    ref = {x['G'] for x in d if Fr(1, 6) < Fr(x['G']) < Fr(1, 4) and all(c['maxlev'] <= 2 for c in x['cells'])}
    mine = set()
    for q in range(2, Q + 1):
        for p in range(q // 6, q // 4 + 1):
            G = Fr(p, q)
            if math.gcd(p, q) == 1 and Fr(1, 6) < G < Fr(1, 4) and finite2(G)[0]: mine.add(str(G))
    return dict(ref=len(ref), mine=len(mine), only_ref=sorted(ref - mine), only_mine=sorted(mine - ref))


def check_ak(n=3000, seed=9901, cut1=Fr(1, 6)):
    R = random.Random(seed); tab = Counter(); dbad = 0
    for _ in range(n):
        G = rand_G(R, 30, 500); sp = 12 * G - 2; th = sp / (2 - sp); beta = 1 - 3 * G
        x0 = H - 2 * G + Fr(R.randint(1, 10 ** 6 - 1), 10 ** 6) * (H - G)
        o, xs = room1(G, x0, 10 ** 5)
        ul = ak_last(th, (((1 - x0) / (2 * beta)) - th) % 1, 10 ** 5)
        p = 'cap' if ul is None else 'climb' if ul < cut1 * (1 - th) else 'fold' if ul < (1 - th) / 3 else 'door'
        tab[(o, p)] += 1
        if o == p == 'door' and xs != 1 - 2 * beta * ul: dbad += 1
    return dict(table={'%s|%s' % k: v for k, v in tab.items()}, bad=sum(v for (a, b), v in tab.items() if a != b), door_state_bad=dbad)


def check_closed(Q):
    rows, bad, ctrl = 0, [], 0
    pos = 0
    for q in range(2, Q + 1):
        for p in range(q // 6, q // 4 + 1):
            G = Fr(p, q)
            if math.gcd(p, q) != 1 or not (Fr(1, 6) < G < Fr(1, 4)): continue
            fin, nd = finite2(G); single = fin and nd == 0
            sp = 12 * G - 2; th = sp / (2 - sp)
            a, b = chain_single(th), closed_single(G)
            rows += 1; pos += single
            if not (single == a == b): bad.append(str(G))
            ctrl += closed_single(G, mod=2) != single
    return dict(rows=rows, single=pos, bad=bad, control_mod2_disagreements=ctrl)


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'all'
    res = {}
    if what in ('model', 'all'): res['model'] = check_model()
    if what in ('census', 'all'): res['census'] = check_census()
    if what in ('ak', 'all'):
        res['ak'] = check_ak(); res['ak_control_cut_1_5'] = check_ak(n=600, cut1=Fr(1, 5))
    if what in ('closed', 'all'): res['closed'] = check_closed(int(sys.argv[2]) if len(sys.argv) > 2 else 160)
    for k, v in res.items(): print(k, json.dumps(v)[:400])
    json.dump(res, open(OUT % what, 'w'), indent=1)
