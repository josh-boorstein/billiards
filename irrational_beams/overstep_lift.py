"""[Deposit] Section 7 and Table 2: the five finite points of T_G with q <= 60 whose cells take steps of size m + 1 (15/52, 19/56, 19/52,
13/32, 19/44): cells, the hypotheses of Theorem 4.4, e_2, and floating-point traces at the gluing root in panels m = 6, 10, 16,
24; control 3/40. Paper: "Non-degenerate finite points of a limit map lift to irrational right triangles with finitely many
perpendicular beams" (in preparation). Research name: probes/s1104_overstep_lift.py, copied verbatim except imports (deposit
names), paths (data/ and figs/ under irrational_beams/) and this paragraph. Run through run_all.py.

s1104 — THE LIFT ALLOWS STEPS OF SIZE m + 1 (beamcorr referee R3 (a), user): the five finite points of T_G with q <= 60 that are not in
range (15/52, 19/56, 19/52, 13/32, 19/44), checked against Definition 4.1 with "in range" replaced by "every step δ <= 1", and their lifts
seen in finite panels.

WHY. Theorem 4.3's proof uses "in range" only to realise each shape by the chord lemma (|Δ| <= m); Remark 2.5 (audited with [LIFT-CONV],
s1048) extends the chord lemma to Δ = m + 1 for m >= 2, and the Reduction lemma allows any δ. So Theorem 4.3 holds for shapes with δ <= 1.
The ledger's §s991 (2) said "Over-step cells take a step m + 1, which no fan in panel m can" — written before Remark 2.5; it is wrong.

ROWS, per point: (a) the cells of the limit calculus at e* = 2G* (s979_limit_census.split_fans, every δ kept), their hit counts and max δ;
(b) s979_lift.check — (H1) tiling, (H2) one gluing cell with a designated pair at each end and single tight constraints elsewhere, (H3)
shared junctions, (H4) γ' != 0 — and s979_lift.second_order's e₂; (c) in panels m = 6, 10, 16, 24: the angle in a window |G - G*| <= 0.03
minimising the measure left uncovered by the shapes' exact fan intervals (s979_fancalc.fan, 40 digits; every fan non-empty, no overlap),
and at that angle a float trace (s979_ftrace.fans, cap 4000) — finite partition? fans = the shapes?
Expected (from the s1104 scratch look): 15/52, 19/56, 19/52, 19/44 pass (b) with e₂ != 0 and, from some panel on, tile exactly (uncovered
< 1e-20) with the float trace finding exactly the shapes; 13/32 fails (b) (a cell with three tight constraints at each end) and never
tiles. CONTROL: 3/40 (in range, lifts, [NCYL-752]) tiles at m = 16. Could come out otherwise: a point passing (b) whose float partition at
the root is not the shapes (Remark 2.5 or the extension wrong), or 13/32 tiling.
PRIOR ART: rulings.py --grep over-step → [NCYL-753] (renormalization does not carry over-step points), [NCYL-752]/[NCYL-759] (own-shape
lifts, in range only), [NCYL-758] (two senses of in-range); general_triangles.md §s991 (2) (the false "no fan can take m + 1"), §s980 (4)
(13/32 at a₁ = 12, inconclusive); audits/s1074_open_problem_states.md row s973-d. No lift of an over-step point recorded.
DATA: data/s979_limit_census_Q60.json (in-range points only); data/s980_selfsim_towers.json (over-step seeds). → none for over-step lifts.
Usage: python probes/s1104_overstep_lift.py → data/s1104_overstep_lift.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
from fractions import Fraction as Fr

from mpmath import mp, mpf, pi

import fancalc as FC
import lift_check as L
import limit_census as C
from fan_trace import fans as ffans

mp.dps = 40
POINTS = ['15/52', '19/56', '19/52', '13/32', '19/44']
CONTROL = '3/40'


def uncovered(al, Ds):
    iv = []
    for D in Ds:
        f = FC.fan(al, D)
        if f is None or f.get('empty'): return None
        lo, hi = max(f['lo'], mpf(0)), min(f['hi'], mpf(1))
        if hi <= lo: return None
        iv.append((lo, hi))
    iv.sort(); x = mpf(0); g = mpf(0)
    for lo, hi in iv:
        if lo < x - mpf(10) ** -25: return None
        g += max(lo - x, 0); x = max(x, hi)
    return g + max(1 - x, 0)


def best_angle(Ds, m, G0, w=0.03, N=300):
    best = None
    for k in range(N + 1):
        a = pi / (2 * (m + mpf(G0 - w + 2 * w * k / N))); v = uncovered(a, Ds)
        if v is not None and (best is None or v < best[1]): best = (a, v)
    if best is None: return None
    a, v = best; h = pi / (2 * (m + G0)) * 2 * w / N / (m + G0)
    for _ in range(80):
        c = [t for t in ((uncovered(x, Ds), x) for x in (a - h, a - h / 2, a, a + h / 2, a + h)) if t[0] is not None]
        v, a = min(c); h /= 2
    return a, v


def run(G):
    e = 2 * Fr(G)
    closed, opened = C.split_fans(e, cap=2000, maxpieces=20000)
    cells = sorted(C.merge(closed), key=lambda z: -z[0])
    toks = [C.tok(st) for lo, hi, st in cells]
    rec = dict(G=G, open_measure=str(opened), hits=[len(st) for _, _, st in cells], max_delta=max(d for _, _, st in cells for _, d in st),
               shapes=toks)
    chk = L.check(G, toks, str(e))
    rec['check'] = {k: chk.get(k) for k in ('ok', 'tiles', 'pattern', 'glue_fan', 'gprime', 'shared')}
    rec['degenerate'] = [(d['fan'], d['lo'], d['hi']) for d in chk.get('degenerate', [])]
    if chk['ok']:
        so = L.second_order(toks, str(e)); rec['e2'] = str(so['e2'])
    panels = []
    for m in (6, 10, 16, 24):
        Ds = [[sg * (m + d) for sg, d in L.expand(t)] for t in toks]
        r = best_angle(Ds, m, float(Fr(G)))
        if r is None: panels.append(dict(m=m, valid_angle=False)); continue
        a, v = r; x = float(2 * a / pi)
        Fn = ffans(x, N=300, maxstep=4000)
        openm = sum(h - l for l, h, st, why in Fn if why != 'headon')
        words = sorted(tuple(st) for l, h, st, why in Fn if h - l > 1e-7 and why == 'headon')
        panels.append(dict(m=m, G=float(pi / (2 * a) - m), uncovered=float(v), float_open=openm, float_fans=len(words),
                           fans_are_shapes=words == sorted(tuple(D) for D in Ds)))
    rec['panels'] = panels
    return rec


def main():
    out = dict(points=[run(G) for G in POINTS], control=run(CONTROL))
    for r in out['points'] + [out['control']]:
        print(r['G'], 'hits', r['hits'], 'max δ', r['max_delta'], 'check', r['check']['ok'], 'e2', r.get('e2'),
              [(p['m'], p.get('fans_are_shapes'), '%.0e' % p['uncovered'] if 'uncovered' in p else '-') for p in r['panels']], flush=True)
    P = {r['G']: r for r in out['points']}
    for G in ('15/52', '19/56', '19/52', '19/44'):
        r = P[G]
        assert r['max_delta'] == 1 and r['check']['ok'] and Fr(r['e2']) != 0, G
        good = [p for p in r['panels'] if p.get('fans_are_shapes')]
        assert good and all(p['uncovered'] < 1e-20 and p['float_open'] == 0 for p in good), G
        assert r['panels'][-1].get('fans_are_shapes'), G          # m = 24
    assert not P['13/32']['check']['ok'] and not any(p.get('fans_are_shapes') for p in P['13/32']['panels'])
    assert out['control']['panels'][2].get('fans_are_shapes')     # 3/40 at m = 16
    json.dump(out, open('data/overstep_lift.json', 'w'), indent=1, default=str)
    print('wrote data/overstep_lift.json')


if __name__ == '__main__':
    main()
