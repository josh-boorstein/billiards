"""[Deposit] Helper: orbit(G, s, cap), the exact T_G orbit of a launch with its maximal level, imported by strip_census.py and
recurring_tails.py. Paper III: "The limit map of perpendicular beams in right triangles III: one continued-fraction rule for the
staying finite points on the bottom strip of every scale". Research name: probes/s1006_inrange_levels.py, copied verbatim except
imports (deposit names), paths (data/ and figs/ under tg_limit_map/) and this paragraph. Only orbit is used here; its main block
reads a research census not in the deposit.

s1006 — keeper: the two meanings of IN RANGE for T_G's finite points are DIFFERENT objects when K >= 0.
general_triangles.md §s1004b (2)↓s1006 ⊕ rulings.md [NCYL-758].

OBJECTS.  T_G and delta exactly as paper 2 (tex/beam2/beam2.tex) Def def:TG, def:finite: n_nu = floor(y_nu - mu_{nu+1} G + 1/2),
  delta_{nu+1} = -sgn(y_nu) (n_nu - n_{nu-1}), n_{-1} = 0; fold = Fix(iota T_G).  PAPER-in-range := every step delta <= 0.
  LEDGER-in-range (§s1004b, [NF-K], [W-CF-K], [INRANGE-4Q]) := every level |mu| <= K + 2 in panel K
  (G in (1/(2(K+2)(K+3)), 1/(2(K+1)(K+2))); K = -1 is (1/4, 1/2), where 'levels <= 1' = 'stays in the first pair').
POST HOC (written after data/scratch/s1006/inrange*.py had been read — reproductions, not a pre-registered test):
  (P1) levels <= K + 2 => every delta <= 0, random rational (G, s), K = -1..3.        expect 0 bad
  (P2) does an orbit reaching level K + 3 have a delta > 0 at or before arriving there?  K = -1: yes on G >= 1/3 ([CLIMB-OVERSTEP];
       CONTROL — it fires: the delta convention reproduces the paper's Lemma overstep), not always on (1/4, 1/3) (Lemma climbs, rho = 3).
       K >= 0: count the 'no' rows — they are climbs past level K + 2 that are NOT over-steps.
  (P3) the 18 panel-1 points §s1004b (5) calls 'NOT in-range (levels 4-5)': max level and delta > 0 over 3000 launches each.
  (P4) panel-1 all-level census (q <= 240, data/scratch/s1004/step2/panel1_Q240.json): strip of each finite point.
PRIOR ART: §s1004b (2), (5); paper 2 Def def:finite, Lemma overstep, Lemma climbs; rulings.py --grep in-range / over-step -> [NCYL-752],
  [NCYL-753] (over-steps at K = -1, delta > 0 — consistent; nothing on K >= 0).
DATA: data_index.py --grep panel -> none; census file above.
Usage: probes/s1006_inrange_levels.py  -> data/s1006_inrange_levels.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import os, sys, json, math, random
from fractions import Fraction as Fr
from collections import Counter
H = Fr(1, 2)
ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, 'data', 's1006_inrange_levels.json')


def sgn(y): return 1 if y > 0 else -1


def orbit(G, s, cap):
    """-> (outcome, max level, index of first delta > 0 or None, {level: first index reaching it})."""
    mu, y, nprev = 0, s / 2, 0
    first_pos, first_hi, maxlev = None, {}, 0
    for nu in range(cap):
        mp = mu + sgn(y); n = math.floor(y - mp * G + H); yp = y - 2 * mp * G - 2 * n
        if -sgn(y) * (n - nprev) > 0 and first_pos is None: first_pos = nu
        if (mp, yp) == (-mu - sgn(y), y): return 'fold', maxlev, first_pos, first_hi
        maxlev = max(maxlev, abs(mp))
        for L in range(1, abs(mp) + 1): first_hi.setdefault(L, nu)
        mu, y, nprev = mp, yp, n
    return 'cap', maxlev, first_pos, first_hi


def bounds(K):
    return Fr(1, 2 * (K + 2) * (K + 3)), (Fr(1, 2 * (K + 1) * (K + 2)) if K >= 0 else H)


def main():
    R = random.Random(1); res = {}
    for K in range(-1, 4):
        lo, hi = bounds(K); tab = Counter(); ex = []
        for _ in range(600):
            while True:
                q = R.randint(20, 400); p = R.randint(1, q - 1); G = Fr(p, q)
                if lo < G < hi and math.gcd(p, q) == 1: break
            for _ in range(6):
                s = Fr(R.randint(1, 10 ** 6 - 1), 10 ** 6); o, ml, fp, fh = orbit(G, s, 4000)
                if ml >= K + 3:
                    ok = fp is not None and fp <= fh[K + 3]
                    key = 'P2 overstep' if ok else 'P2 no-overstep'
                    if K == -1: key += ' G>=1/3' if G >= Fr(1, 3) else ' G<1/3'
                    tab[key] += 1
                    if not ok and o == 'fold' and len(ex) < 4: ex.append([str(G), str(s), ml])
                else:
                    tab['P1 ok' if fp is None else 'P1 BAD'] += 1
        res['K=%d' % K] = {'counts': dict(tab), 'examples_no_overstep_fold': ex}
        print('K =', K, dict(tab))
    pts = ('3/40 5/68 7/96 9/124 11/152 13/180 15/208 17/236 9/116 13/168 17/220 11/184 11/148 7/92 13/172 13/176 17/232 '
           '19/240').split()
    p3 = {}
    for t in pts:
        G = Fr(t); n = 3000; mls, pos, caps = [], 0, 0
        for i in range(1, n):
            o, ml, fp, _ = orbit(G, Fr(2 * i - 1, 2 * n) + Fr(1, 10 ** 7), 5000)
            mls.append(ml); pos += fp is not None; caps += o == 'cap'
        p3[t] = {'max_level': max(mls), 'launches_delta_pos': pos, 'capped': caps}
    print('P3:', {t: (v['max_level'], v['launches_delta_pos'], v['capped']) for t, v in p3.items()})
    cen = json.load(open(os.path.join(ROOT, 'data', 'scratch', 's1004', 'step2', 'panel1_Q240.json')))
    c = 11; p4 = Counter()
    for t in cen:
        x = 1 / (2 * Fr(t)); p4['bottom' if x >= c else ('middle' if x >= 9 else 'upper')] += 1
    print('P4:', dict(p4))
    ok = (all('P1 BAD' not in v['counts'] for v in res.values())
          and res['K=-1']['counts'].get('P2 no-overstep G>=1/3', 0) == 0
          and all(v['launches_delta_pos'] == 0 and v['capped'] == 0 and v['max_level'] >= 4 for v in p3.values()))
    out = {'P1_P2': res, 'P3': p3, 'P4_panel1_strips': dict(p4), 'ALL_OK': ok}
    json.dump(out, open(OUT, 'w'), indent=1); print('ALL_OK' if ok else 'FAIL', '->', OUT)


if __name__ == '__main__':
    main()
