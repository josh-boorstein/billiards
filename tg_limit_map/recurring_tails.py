"""[Deposit] New (a thin driver over strip_census.py's record and its instruments; no research counterpart). Section 5 of III, "Beyond
the bottom strips": the finite points one room up (in range, cells reaching level K + 3 or K + 4) number 11, 5, 2 for
K = 0, 1, 2 at q <= 300, 400, 500, against 25, 13, 8 points of the class (1.1); and, at the cap 10q + 100, ten points of the
scale-dependence sentence that follows ([c_K; 4, 3] at K = 0, 1, 2 (G = 13/136, 13/292, 13/500), [c_K; 2, 7],
[c_K; 2, 1, 1, 2], [c_K; 1, 2, 1, 3] at K = 0, 1 finite; [11; 2, 5] and [19; 2, 3] finite, [5; 2, 5], [5; 2, 3], [11; 2, 3]
and [19; 2, 7] not) -- the whole table K = 0..5, with certificates, is oneroom.py. (c_K = K^2 + 5K + 5.) Paper III: "The limit map of perpendicular beams in right triangles III: one continued-fraction rule for the staying finite points on the bottom strip of every scale".

The counts are read from data/strip_census.json (strip_census.py, which must run first). The ten expansions are each re-tested
directly with strip_census's own instruments (limit_census.split_fans for finiteness, inrange_levels.orbit at each cell's
midpoint for the maximal level), at the cap of the research check of the four non-recurring ones, 10q + 100 (the census itself
uses 3q + 40); [19; 2, 7] (q = 584) lies beyond the census range and is decided only here.

Usage: python recurring_tails.py   (after python strip_census.py 0:300 1:400 2:500)
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import json
from fractions import Fraction as Fr

from limit_census import split_fans, merge
from inrange_levels import orbit


def c_K(K):
    return K * K + 5 * K + 5


def from_cf(digs):
    v = Fr(digs[-1])
    for a in reversed(digs[:-1]):
        v = a + 1 / v
    return v


def G_of(digs):
    return 1 / (2 * from_cf(digs))


def finite_and_level(G):
    q = G.denominator
    closed, opened = split_fans(2 * G, cap=10 * q + 100, maxpieces=40000)
    if opened != 0:
        return False, None, None
    fans = merge(closed)
    ml = max(orbit(G, (f[0] + f[1]) / 2, 20 * q + 200)[1] for f in fans)
    return True, ml, any(d > 0 for f in fans for sg, d in f[2])


def main():
    res = []

    def chk(label, ok):
        res.append(ok)
        print(f'  [{"ok" if ok else "FAIL"}] {label}', flush=True)

    cen = json.load(open('data/strip_census.json'))
    up = {}
    for K, qmax, n_up, n_cls in ((0, 300, 11, 25), (1, 400, 5, 13), (2, 500, 2, 8)):
        rec = cen['K=%d' % K]
        fin = rec['finite']
        room_up = [r for r in fin if r['maxlevel'] > K + 2]
        cls = [r for r in fin if r['in_class']]
        up[K] = {r['G'] for r in room_up}
        chk(f'K = {K}, q <= {rec["Qmax"]}: {rec["tested"]} G tested on the bottom and middle strips, {len(fin)} finite; one room up '
            f'(a level > K + 2): {len(room_up)}, all on the bottom strip, all in range (no step delta > 0), none in the class, '
            f'reaching levels {sorted({r["maxlevel"] for r in room_up})}; in the class: {len(cls)}; middle strip: '
            f'{sum(r["strip"] == "middle" for r in fin)} (paper: {n_up} against {n_cls})',
            rec['Qmax'] == qmax and len(room_up) == n_up and len(cls) == n_cls
            and all(r['strip'] == 'bottom' and not r['delta_pos'] and not r['in_class'] for r in room_up)
            and {r['maxlevel'] for r in room_up} <= {K + 3, K + 4}
            and all(r['maxlevel'] <= K + 2 for r in cls) and len(fin) == len(room_up) + len(cls))
    rec_tails = [([4, 3], (0, 1, 2)), ([2, 7], (0, 1)), ([2, 1, 1, 2], (0, 1)), ([1, 2, 1, 3], (0, 1))]
    for tail, Ks in rec_tails:
        Gs = [G_of([c_K(K)] + tail) for K in Ks]
        inc = all(str(G) in up[K] for G, K in zip(Gs, Ks))
        direct = [finite_and_level(G) for G in Gs]
        dok = all(f and ml in (K + 3, K + 4) and not dp for (f, ml, dp), K in zip(direct, Ks))
        chk(f'[c_K; {", ".join(map(str, tail))}] at K = {", ".join(map(str, Ks))}: G = {", ".join(map(str, Gs))} -- one room up in the '
            f'census: {inc}; re-tested at cap 10q + 100: finite with max level {[d[1] for d in direct]}: {dok}', inc and dok)
    if [str(G_of([c_K(K)] + [4, 3])) for K in (0, 1, 2)] != ['13/136', '13/292', '13/500']:
        chk('[c_K; 4, 3] is G = 13/136, 13/292, 13/500', False)
    for digs, want in (([11, 2, 5], True), ([19, 2, 3], True), ([5, 2, 5], False), ([5, 2, 3], False), ([11, 2, 3], False), ([19, 2, 7], False)):
        G = G_of(digs)
        f, ml, dp = finite_and_level(G)
        chk(f'[{digs[0]}; {", ".join(map(str, digs[1:]))}] = 1/(2G), G = {G}: finite at cap 10q + 100: {f}'
            + (f' (max level {ml})' if f else '') + f' (paper: {"finite" if want else "not finite"})', f == want)
    print('ALL OK' if all(res) else 'FAILED')


if __name__ == '__main__':
    main()
