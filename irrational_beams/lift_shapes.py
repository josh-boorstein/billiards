"""[Deposit] Helper: shape_of(G), the cells of T_G at a rational G from the exact limit splitting, imported by effective_M.py and threshold_predict.py. Paper: "Non-degenerate finite points of a limit map lift to irrational right triangles with finitely many perpendicular beams" (in preparation). Research name: probes/s990_lift_check.py, copied verbatim except imports (deposit names), paths (data/ under irrational_beams/) and this paragraph. Only shape_of is used here; the modes lift and e2 read research inputs (data/scratch/s990/...) that are not in the deposit.

s990 — do the (1/6,1/4) finite points of T_G LIFT (Theorem L) and are the lifts IRRATIONAL ([LIFT-IRR]: e2 != 0)? (user s990: *so this
would again give CF lifts to irrational with finite partitions?*). DESCRIPTIVE census, post hoc (no law registered before the run).
Input: data/scratch/s990/F2_Q320.json (the 93 finite level-<=2 points q <= 320 from probes/s990_two_room.py's two-room census).
Per point: the exact limit fans (s979_limit_census.split_fans), Theorem L's non-degenerate pattern (s979_lift.check: ONE gluing fan with two
tight constraints at each end, every other end one, shared junctions), and for degenerate shapes the first-order tiling test
(s979_limit_census.degenerate_lift, [NCYL-752]'s control). At every Theorem-L-ok point: e2 = s979_lift.second_order (the gluing fan's pair).
PRIOR ART: [NCYL-752] (q <= 60: 5/24, 13/60 non-degenerate; 3/16, 7/32 degenerate-but-lift; 5/28, 7/40, 9/40, 9/52, 11/52 do not);
§s984 [TOWER-LIFT] (C lifts, gluing at the BOTTOM fan); §s989 [E2-ODD] (e2 = N/(48Q^3), N odd on C); §s988 [LIFT-IRR].
DATA: data/s979_limit_census_Q60.json (reproduced on the q <= 60 points: 5/24 ok, 5/28 degenerate-fail, 13/60 ok, 11/52 first-order ok
non-strict).
Usage: probes/s990_lift_check.py [lift|e2]  -> data/scratch/s990/lift_census.json, data/scratch/s990/e2_lok.json
(the s990 run that produced those files used the identical code as data/scratch/s990/lift_census.py ⊕ e2_lok.py)
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json, sys, time
from fractions import Fraction as Fr
from limit_census import split_fans, merge, tok, degenerate_lift
import lift_check as L


def shape_of(G):
    closed, opened = split_fans(2 * G, cap=3 * G.denominator + 40, maxpieces=20000)
    fans = merge(closed)
    return opened, fans, [tok(f[2]) for f in sorted(fans, key=lambda f: -f[0])]


def lift():
    out = []
    for p in sorted(json.load(open('data/scratch/s990/F2_Q320.json')), key=lambda p: p['q']):
        G = Fr(p['G']); t0 = time.time()
        opened, fans, shape = shape_of(G)
        r = L.check(str(G), shape, 2 * G)
        row = dict(G=p['G'], q=p['q'], nd=p['nd'], opened=str(opened), over=any(d > 0 for f in fans for _, d in f[2]), nfans=len(fans),
                   hits=[len(f[2]) for f in sorted(fans, key=lambda f: -f[0])], ok=r['ok'], degenerate=bool(r.get('degenerate')), why=r.get('why'))
        if not r['ok'] and r.get('degenerate'):
            row['first_order'] = degenerate_lift(shape, 2 * G)
        row['sec'] = round(time.time() - t0, 1)
        out.append(row); print(json.dumps(row), flush=True)
    json.dump(out, open('data/scratch/s990/lift_census.json', 'w'), indent=0)


def e2():
    rows = json.load(open('data/scratch/s990/lift_census.json'))
    out = []
    for r in sorted((r for r in rows if r['ok']), key=lambda r: (r['nd'] > 0, r['q'])):
        G = Fr(r['G']); _, _, shape = shape_of(G)
        chk = L.check(r['G'], shape, 2 * G); so = L.second_order(shape, 2 * G)
        out.append(dict(G=r['G'], tau=str(1 / (12 * (Fr(1, 4) - G))), nd=r['nd'], glue_fan=chk.get('glue_fan'), e2=so['e2']))
        print(json.dumps(out[-1]), flush=True)
    json.dump(out, open('data/scratch/s990/e2_lok.json', 'w'), indent=0)


if __name__ == '__main__':
    {'lift': lift, 'e2': e2}[sys.argv[1] if len(sys.argv) > 1 else 'lift']()
