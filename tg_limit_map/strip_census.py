"""[Deposit] Section 5 of III, "Beyond the bottom strips": the exact search of every finite point of T_G on the bottom and middle strips of the
scales K = 0, 1, 2 (q <= 300, 400, 500; every launch interval followed in rational arithmetic, step cap 3q + 40), all levels; per
point the maximal level, any step delta > 0, membership of the class (1.1). The finite points one room up are those with a level
above K + 2; its record also feeds Figure 1 of III. Paper III: "The limit map of perpendicular beams in right triangles III: one
continued-fraction rule for the staying finite points on the bottom strip of every scale". Research name:
data/scratch/s1006/census.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under tg_limit_map/) and this
paragraph. Run through run_all.py (python strip_census.py 0:300 1:400 2:500).

All-level census of T_G finite points on the BOTTOM and MIDDLE strips of scales K (s1006, step (2)).
finite := s979 split_fans(2G, cap=3q+40) leaves no open measure (all levels, any delta). Per finite point: max level
(exact orbit at each fan's midpoint), any step delta>0, whether in the [W-CF-K] class. Writes JSON after every K."""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import sys, os, json, math
sys.path[:0] = ['.']
from fractions import Fraction as Fr
from limit_census import split_fans, merge
from inrange_levels import orbit
OUT = 'data/strip_census.json'
def cf(x):
    out = []
    while True:
        a = math.floor(x); out.append(a); x -= a
        if x == 0: return out
        x = 1 / x
def in_class(G, K):
    a = cf(1 / (2 * G)); c = K * K + 5 * K + 5
    if a[0] != c: return False
    d = a[1:]; n = len(d)
    return n % 2 == 1 and d[0] % 2 == 1 and all(x % 2 == 0 for x in d[1:]) and (n > 1 or d[0] >= 3)
plan = [(int(k), int(qm)) for k, qm in (x.split(':') for x in sys.argv[1:])]
res = json.load(open(OUT)) if os.path.exists(OUT) else {}
for K, Qmax in plan:
    c = K * K + 5 * K + 5
    lo, mid_hi = Fr(1, 2 * (K + 2) * (K + 3)), Fr(1, 2 * (K + 2) ** 2)
    rows, tested = [], 0
    for q in range(2, Qmax + 1):
        for p in range(math.floor(lo * q) + 1, math.floor(mid_hi * q) + 1):
            G = Fr(p, q)
            if math.gcd(p, q) != 1 or not (lo < G <= mid_hi): continue
            tested += 1
            closed, opened = split_fans(2 * G, cap=3 * q + 40)
            if opened != 0: continue
            fans = merge(closed)
            ml = max(orbit(G, (f[0] + f[1]) / 2, 20 * q + 200)[1] for f in fans)
            pos = any(d > 0 for f in fans for sg, d in f[2])
            strip = 'bottom' if 1 / (2 * G) >= c else 'middle'
            rows.append(dict(G=str(G), q=q, strip=strip, nfans=len(fans), maxlevel=ml, delta_pos=pos, in_class=in_class(G, K)))
            print(K, G, strip, len(fans), ml, pos, rows[-1]['in_class'], flush=True)
    res['K=%d' % K] = dict(Qmax=Qmax, cap='3q+40', tested=tested, finite=rows)
    json.dump(res, open(OUT, 'w'), indent=0)
    nb = [r for r in rows if r['maxlevel'] > K + 2]
    print(f'K={K} q<={Qmax}: tested {tested}, finite {len(rows)}, level>K+2: {len(nb)}, '
          f'bottom not in class: {sum(r["strip"]=="bottom" and not r["in_class"] for r in rows)}, middle: {sum(r["strip"]=="middle" for r in rows)}', flush=True)
