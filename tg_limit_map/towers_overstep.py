"""[Deposit] New (a thin driver over selfsim_towers.py; no research counterpart). Section 5 of III, "Not in range": with denominator at
most 60 there are five finite points of T_G in (1/4, 1/2) that are not in range (15/52, 19/56, 19/52, 13/32, 19/44), and none of
the 140 points of their predicted towers has the predicted cells within the step caps (at 106 the mismatch does not depend on
the caps); Problem 2 of III repeats the 140. Paper III: "The limit map of perpendicular beams in right triangles III: one continued-fraction rule for the staying finite points on the bottom strip of every scale".

It runs selfsim_towers.main's tower stage (T2) over these five seeds only, with the same parameters as the research record
(cap 2000 for the seeds, 4 x 2000 = 8000 for the tower points; c1 = 1..4, c2 = 4, 8, 12 at depth 1, then c1 <= 2, c2 <= 8 from
the depth-1 points with c1 <= 2, c2 <= 8: 12 + 16 = 28 points per seed), and compares each tower point's partition with
selfsim_towers.predict (the cells of III's copy (S)). selfsim_towers scores a point as "has the predicted cells" only if its partition is
finite at the cap AND equal to the prediction. At a point whose partition is still open at the cap that verdict is not decided by
the comparison, so this driver also asks whether the MISMATCH is decided anyway: some closed cell found that is not predicted, or
some predicted cell closing within the cap that is not found (a closed piece of split_fans is an exact cell of the leg) -- counted
only where the depth-1 parent is itself finite at the seed cap (selfsim_towers predicts a depth-2 point from its parent's
partition at that cap, open or not; this driver does the same and reports how many parents were open).
It also checks that the five seeds are the finite points of (1/4, 1/2), q <= 60, with a step delta > 0, and that each is finite.

Usage: python towers_overstep.py -> data/towers_overstep.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import json
import math
import time
from fractions import Fraction as Fr

from limit_census import split_fans, merge
from selfsim_towers import partition, predict, same

SEEDS = ['15/52', '19/56', '19/52', '13/32', '19/44']
CAP = 2000


def main():
    t0 = time.time()
    over = []
    for q in range(2, 61):
        for p in range(1, q):
            G = Fr(p, q)
            if math.gcd(p, q) != 1 or not (Fr(1, 4) < G < Fr(1, 2)):
                continue
            closed, opened = split_fans(2 * G, cap=CAP, maxpieces=40000)
            if opened == 0 and any(d > 0 for f in merge(closed) for sg, d in f[2]):
                over.append(str(G))
    print(f'finite points of T_G in (1/4, 1/2), q <= 60, with a step delta > 0: {over} ({time.time() - t0:.0f} s)', flush=True)
    rows = []
    for g2 in map(Fr, SEEDS):
        level = [g2]
        for depth in (1, 2):
            nxt = []
            for gg in level:
                op2, fans2 = partition(gg, CAP)              # as selfsim_towers.main: the parent at the seed cap, open or not
                t = 2 - 4 * gg
                for c1 in range(1, 5):
                    for c2 in (4, 8, 12):
                        if depth == 2 and (c1 > 2 or c2 > 8):
                            continue
                        sig = 1 / (c1 + 1 / (c2 + t))
                        G = Fr(1, 2) - sig / 4
                        op, fans = partition(G, CAP * 4)
                        pred = predict(fans2, c1, c2, t)
                        has = op == 0 and same(pred, fans)
                        extra = [f for f in fans if f not in pred]                       # closed cells not predicted
                        missing = [f for f in pred if f[2] <= CAP * 4 and f not in fans]  # predicted, short enough, not found
                        rows.append(dict(seed=str(g2), depth=depth, c1=c1, c2=c2, G=str(G), q=G.denominator, finite=op == 0,
                                         open=float(op), has_predicted_cells=has, parent=str(gg), parent_finite=op2 == 0,
                                         mismatch_decided=bool(op2 == 0 and (extra or missing)),
                                         n_extra=len(extra), n_missing=len(missing)))
                        if depth == 1 and c1 <= 2 and c2 <= 8:
                            nxt.append(G)
            level = nxt
        print(f'seed {g2}: {sum(r["seed"] == str(g2) for r in rows)} tower points ({time.time() - t0:.0f} s)', flush=True)
    n = len(rows)
    has = sum(r['has_predicted_cells'] for r in rows)
    fin = sum(r['finite'] for r in rows)
    dec = sum(r['mismatch_decided'] for r in rows)
    pop = sum(not r['parent_finite'] for r in rows)
    json.dump(dict(over_step_q60=over, rows=rows, n=n, has_predicted=has, finite=fin, mismatch_decided=dec, parent_open=pop,
                   secs=round(time.time() - t0)), open('data/towers_overstep.json', 'w'), indent=1)
    print(f'{n} tower points; {has} with the predicted cells; {fin} finite at cap {CAP * 4}, {n - fin} open at the cap; '
          f'mismatch decided (a cell found and not predicted, or predicted within the cap and not found, the parent finite) at {dec} of {n}; '
          f'{pop} tower points have a depth-1 parent that is open at the seed cap {CAP} (selfsim_towers predicts from its partial partition)')
    ok = sorted(over, key=Fr) == sorted(SEEDS, key=Fr) and n == 140 and has == 0
    print('ALL OK' if ok else 'FAILED')


if __name__ == '__main__':
    main()
