"""[Deposit] New (a thin driver over limit_census.py and lift_check.py; no research counterpart). Section 7 of the correspondence paper, "Near finite points
of the limit": the counts the paper prints about finite points of T_G.

  (1) q <= 60, in range: reads data/limit_census_Q60.json (written by `python limit_census.py 60`, which keeps only the in-range
      finite points, every step delta <= 0) and data/lift_check.json: 37 points, 28 with every inequality of (H1)-(H5) strict,
      3/16 and 1/16 through (H5) (lift_check.py's second-order slack), the other 7 all below 1/4 and equal to the printed list;
      among those 7, three with two cells doubly tight at an end and two with one cell with four tight constraints at each end.
  (2) q <= 60, not in range: limit_census.split_fans over every G in (1/4, 1/2), q <= 60, at limit_census.main's cap (400), and
      the finite points with a step delta > 0 (the points limit_census.main skips): the five printed.
  (3) The upper strip of scale 1 (6 < xi = 1/(2G) < 9), q <= 240: every G there split exactly (cap 3q + 40, as lift_shapes.shape_of);
      the finite points with every step delta <= 0 and every level |mu| <= 3 (staying at the scale); at each,
      lift_check.check and lift_check.second_order: the printed nine, five non-degenerate with kappa != 0.
      (The research census behind the nine used the room normal form, probes/s1004b_panels.nf_walk, which is not in the
      deposit; here finiteness is decided by the exact splitting itself, so a disagreement would show as a different count.)

Usage: python limit_points.py   (after python lift_check.py and python limit_census.py 60)
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
import math
from fractions import Fraction as Fr

import lift_check as L
from limit_census import split_fans, merge, tok

OTHER7 = ['5/28', '7/32', '3/40', '7/40', '9/40', '9/52', '11/52']
NOT_IN_RANGE = ['15/52', '19/56', '19/52', '13/32', '19/44']


def levels(steps):
    """max |k1| along a step word (sg, delta); |mu| = |k1| (k1' = -k1 + sg)."""
    k1, mx = 0, 0
    for sg, _ in steps:
        k1 = -k1 + sg
        mx = max(mx, abs(k1))
    return mx


def main():
    res = []

    def chk(label, ok):
        res.append(ok)
        print(f'  [{"ok" if ok else "FAIL"}] {label}', flush=True)

    cen = json.load(open('data/limit_census_Q60.json'))
    so = {r['name']: r for r in json.load(open('data/lift_check.json'))['second_order']}
    strict = [r['G'] for r in cen if r['lift_ok']]
    rest = [r for r in cen if not r['lift_ok']]
    h5 = [r['G'] for r in rest if r['G'] in ('3/16', '1/16')]
    h5ok = (float(Fr(so['N3']['t4>-1']['order1'])) > 0 and float(Fr(so['Z']['t4>-1']['order1'])) > 0)
    others = sorted((r['G'] for r in rest if r['G'] not in ('3/16', '1/16')), key=Fr)
    chk(f'q <= 60: {len(cen)} in-range finite points of T_G (paper: 37)', len(cen) == 37)
    chk(f'{len(strict)} with every inequality of (H1)-(H5) strict, and 3/16, 1/16 through (H5) (third constraint slack at order '
        f'alpha^2, positive): {len(strict) + len(h5)} non-degenerate (paper: 28 + 2 = 30)', len(strict) == 28 and len(h5) == 2 and h5ok)
    chk(f'the other {len(others)}: {", ".join(others)} -- all G < 1/4 (paper: 7/32, 3/40, 5/28, 7/40, 9/40, 9/52, 11/52)',
        others == sorted(OTHER7, key=Fr) and all(Fr(g) < Fr(1, 4) for g in others))
    deg = {r['G']: r['degenerate'] for r in rest}
    two = [g for g in ('5/28', '7/40', '9/40', '9/52', '11/52')
           if sum(1 for x in deg[g] if len(x['lo']) == 2 and len(x['hi']) == 2) == 2 and len(deg[g]) == 2]
    four = [g for g in ('5/28', '7/40', '9/40', '9/52', '11/52') if len(deg[g]) == 1 and len(deg[g][0]['lo']) == 4 and len(deg[g][0]['hi']) == 4]
    chk(f'of 5/28, 7/40, 9/40, 9/52, 11/52: two cells with two tight constraints at an end at {", ".join(two)}; one cell with four at '
        f'each end at {", ".join(four)} (paper: three and two)', len(two) == 3 and len(four) == 2)

    over = []
    for q in range(2, 61):
        for p in range(1, q):
            G = Fr(p, q)
            if math.gcd(p, q) != 1 or not (Fr(1, 4) < G < Fr(1, 2)):
                continue
            closed, opened = split_fans(2 * G, cap=400)
            if opened != 0:
                continue
            fans = merge(closed)
            if any(d > 0 for f in fans for sg, d in f[2]):
                over.append(str(G))
    chk(f'q <= 60, (1/4, 1/2): finite points with a step beyond m (not in range): {", ".join(over)} '
        f'(paper: 15/52, 19/56, 19/52, 13/32, 19/44)', sorted(over, key=Fr) == sorted(NOT_IN_RANGE, key=Fr))

    up = []
    for q in range(2, 241):
        for p in range(1, q):
            G = Fr(p, q)
            if math.gcd(p, q) != 1 or not (Fr(1, 18) < G < Fr(1, 12)):
                continue
            closed, opened = split_fans(2 * G, cap=3 * q + 40, maxpieces=20000)
            if opened != 0:
                continue
            fans = merge(closed)
            if any(d > 0 for f in fans for sg, d in f[2]) or max(levels(f[2]) for f in fans) > 3:
                continue
            shape = [tok(f[2]) for f in sorted(fans, key=lambda f: -f[0])]
            r = L.check(str(G), shape, 2 * G)
            e2 = L.second_order(shape, 2 * G)['e2'] if r['ok'] else None
            up.append((str(G), r['ok'], e2))
    nd = [g for g, ok, e2 in up if ok and e2 not in (None, 'None', '0')]
    chk(f'upper strip of scale 1 (6 < xi < 9), q <= 240: {len(up)} finite points staying at the scale ({", ".join(g for g, _, _ in up)}); '
        f'non-degenerate with kappa != 0: {", ".join(nd)} (paper: nine, five)', len(up) == 9 and len(nd) == 5)
    print('ALL OK' if all(res) else 'FAILED')


if __name__ == '__main__':
    main()
