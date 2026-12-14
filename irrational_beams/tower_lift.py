"""[Deposit] Helper: in_class (membership of the continued-fraction class) and from_cf, imported by the gluing note's scripts. Paper:
"Irrational right triangles with finitely many perpendicular beams: the angle equations of a continued-fraction class are matrix
products" (the gluing note, in preparation). Research name: probes/s984_tower_lift.py, copied verbatim except imports (deposit
names) and this paragraph; imported only (its main block, a research check with research paths, is not run).

s984 — queue s980-c: every point of the CF class 𝒞 (the staying finite points of T_G in (¼, ½), [TG-CF-CLASS]) satisfies Theorem L's
hypotheses (H1)–(H5), so lifts at every large a₁ ([LIFT-L]) — the TOWER LIFT, proved by hand in general_triangles.md §s984; this keeper checks
the proof's intermediate claims, not only its conclusion.
THE PROOF'S CLAIMS (registered here before the run; σ = 4(½ − G) = P/Q ∈ 𝒞, so P is odd and G = p/q with q = 4Q):
 (W1) Theorem L's check passes; the gluing fan is the BOTTOM fan (the one containing s = 0); its pair at s = 0 is exactly {p0>0, t_{q/2}}
      (one A-graze, at hit h = q/2); g′ = −q/2; the bottom fan has ℓ hits with q/2 ≤ ℓ < 3q/2 (the bound that excludes a second A-graze
      at 3q/2); every other fan end has exactly one tight constraint (deduped).
 (W2) (P), the mechanism: every cell endpoint other than the bottom fan's two ends is AFFINE in e across e* (second difference 0 at
      e* ± h, exact), and the bottom fan's two ends are KINKED (second difference ≠ 0) — the kink test is the control that must fire,
      on every point (could come out otherwise: a kinked internal end = a degenerate junction, or an unkinked bottom = no isolated root).
 (W3) the same on two-level towers over the roots [0; c, c′] (c ≤ 3, c′ ∈ {1, 5, 9}), floors c₁ ≤ 2, c₂ ∈ {4, 8} (q far beyond (W1)'s range).
 (W4) on the staying itinerary, t_h(0, e) = (−1)^{h+1}·h·e + (even integer) for every h of every bottom fan (the identity behind the q/2
      rule), exact.
PRIOR ART: rulings.py --grep 'tower lift', 'lift', 'H1 H5', 'gluing', 'CF-SELFSIM' → only [NCYL-752] (5 non-lifters, all at G < ¼) and
[NCYL-753] (over-step points leave the towers) — both outside 𝒞; §s979 (5) checked (H1)–(H5) on the 19 in-range points at q ≤ 60 in
(¼, ½) one by one; nothing proves them along the class.
DATA: data_index.py --grep lift → data/s979_lift.json, data/s979_limit_census_Q{24,60}.json (per-point (H) checks, q ≤ 60, reused here
only as a cross-check of the instrument); data/s983_tg_class.json (the 103 class points at q ≤ 200).
Usage: python probes/s984_tower_lift.py [Qmax=200] → data/s984_tower_lift.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
import math
import sys
import time
from fractions import Fraction as Fr

import lift_check as L
from limit_census import split_fans, merge, tok
from selfsim_towers import cf

OUT = 'data/s984_tower_lift.json'


def in_class(sig):
    c = cf(sig)
    if len(c) % 2 == 1:
        c = c[:-1] + [c[-1] - 1, 1]
    return all(x % 4 == 0 for x in c[1:-1:2]) and c[-1] % 4 == 1


def from_cf(digits):
    x = Fr(0)
    for d in reversed(digits):
        x = 1 / (d + x)
    return x


def fans_at(G, cap):
    closed, op = split_fans(2 * G, cap=cap, maxpieces=max(4000, 40 * cap))
    return op, sorted(merge(closed), key=lambda f: -f[0])           # top → bottom


def endpoint(cons, e, side):
    iv = L.interval(cons, e)
    return None if iv is None else iv[0 if side == 'lo' else 1]


def second_diff(cons, estar, side, h):
    a, b, c = (endpoint(cons, estar - h, side), endpoint(cons, estar, side), endpoint(cons, estar + h, side))
    return None if None in (a, b, c) else (c - b) - (b - a)


def t_at_zero_ok(D, e):
    """(W4): along the staying itinerary D, t_h(0, e) = (−1)^{h+1} h e + even integer, for every h."""
    cons, hits = L.limit_fan(D)
    for hd in hits:
        t = hd['t']
        h = hd['nu']
        if t.e != (-1) ** (h + 1) * h or t.c.denominator != 1 or t.c % 2 != 0 or t.s != (-1) ** h:
            return False
    return True


def analyse(G, cap):
    q = G.denominator
    op, fans = fans_at(G, cap)
    if op != 0:
        return dict(G=str(G), q=q, finite=False)
    shape = [tok(f[2]) for f in fans]
    e = 2 * G
    r = L.check(str(G), shape, e)
    J = len(fans)
    bot = J - 1
    lb = len(fans[bot][2])
    ends = r.get('ends', [])
    glue_pair = sorted(ends[bot]['tight_lo']) if ends else None
    others_single = all(len(x['tight_lo']) == 1 and len(x['tight_hi']) == 1 for i, x in enumerate(ends) if i != bot)
    W1 = (r['ok'] and r.get('glue_fan') == [bot] and glue_pair == sorted(['p0>0', 't%d>-1' % (q // 2)]) and q % 4 == 0
          and Fr(r['gprime']) == -Fr(q, 2) and q // 2 <= lb < 3 * q // 2 and others_single)
    # (W2): affine-across-e* test of every endpoint
    lmax = max(len(f[2]) for f in fans)
    h = Fr(1, 1000 * q * q * (lmax + 2))
    kink_bad, bottom_kinked = [], True
    for i, f in enumerate(fans):
        cons, _ = L.limit_fan(f[2])
        for side in ('lo', 'hi'):
            d = second_diff(cons, e, side, h)
            if i == bot:
                if d is None or d == 0:
                    bottom_kinked = False
            elif d is None or d != 0:
                kink_bad.append((i, side, None if d is None else str(d)))
    W2 = not kink_bad and bottom_kinked
    W4 = t_at_zero_ok(fans[bot][2], e)
    return dict(G=str(G), q=q, finite=True, cf=cf(4 * (Fr(1, 2) - G)), nfans=J, hits=[len(f[2]) for f in fans], ok=r['ok'],
                glue=r.get('glue_fan'), glue_pair=glue_pair, gprime=r.get('gprime'), l_bottom=lb, W1=W1, W2=W2, W4=W4,
                kink_bad=kink_bad[:5], bottom_kinked=bottom_kinked, why=r.get('why'))


def main(Qmax=200):
    t0 = time.time()
    rows = []
    for q in range(2, Qmax + 1):
        for p in range(1, q):
            G = Fr(p, q)
            if math.gcd(p, q) != 1 or not (Fr(1, 4) < G < Fr(1, 2)) or not in_class(4 * (Fr(1, 2) - G)):
                continue
            rows.append(analyse(G, cap=max(400, 4 * q)))
            x = rows[-1]
            print('%-8s W1=%s W2=%s W4=%s hits=%s' % (x['G'], x.get('W1'), x.get('W2'), x.get('W4'), x.get('hits', [])[-3:]), flush=True)
    # (W3) two-level towers over roots
    towers = []
    roots = [[c, cp] for c in (1, 2, 3) for cp in (1, 5, 9)]
    for rt in roots:
        level = [rt]
        for depth in (1, 2):
            nxt = []
            for d in level:
                for c1 in (1, 2):
                    for c2 in (4, 8):
                        dd = [c1, c2] + d
                        sig = from_cf(dd)
                        G = Fr(1, 2) - sig / 4
                        if G.denominator > 3000:
                            continue
                        assert in_class(sig)
                        x = analyse(G, cap=4 * G.denominator)
                        x['depth'] = depth
                        towers.append(x)
                        print('  tower d=%d %-12s q=%-5d W1=%s W2=%s W4=%s' % (depth, x['G'], x['q'], x.get('W1'), x.get('W2'), x.get('W4')),
                              flush=True)
                        nxt.append(dd)
            level = nxt
    allr = rows + towers
    summ = dict(Qmax=Qmax, n_class=len(rows), n_finite=sum(r['finite'] for r in rows),
                W1=sum(bool(r.get('W1')) for r in rows), W2=sum(bool(r.get('W2')) for r in rows), W4=sum(bool(r.get('W4')) for r in rows),
                n_towers=len(towers), W3_W1=sum(bool(r.get('W1')) for r in towers), W3_W2=sum(bool(r.get('W2')) for r in towers),
                W3_W4=sum(bool(r.get('W4')) for r in towers), tower_maxq=max((r['q'] for r in towers), default=None),
                control_bottom_kinked=sum(bool(r.get('bottom_kinked')) for r in allr), n_all=len(allr),
                fails=[r['G'] for r in allr if not (r.get('W1') and r.get('W2') and r.get('W4'))], secs=round(time.time() - t0, 1))
    json.dump(dict(summary=summ, rows=rows, towers=towers), open(OUT, 'w'), indent=1, default=str)
    print(json.dumps(summ, indent=1))


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 200)
