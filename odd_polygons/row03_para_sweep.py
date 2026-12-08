"""[Deposit] Table A.3 row 3, Proposition 4.3: the parallelogram (5,2,5,2)/7, area test and exact sweep. Paper: "Non-periodic perpendicular billiards in rational polygons of every odd denominator N >= 15". Research name: probes/s1079_para_field.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under odd_polygons/) and this paragraph. Run through run_all.py; the usage lines below are the research repo's. Bracketed IDs and section marks (§sNNN) refer to the project's internal ledgers.

s1079 keeper (queue `s1077-a`): which side ratios rho of the parallelogram (5,2,5,2)/7 carry a free region?

PRE-REGISTERED (s1079, before any row of this file was run).
  Hand argument (necessary condition, to be written up only if the rows agree): sides u (angle 0) and rho*w, w = a unit
  vector at angle m*pi/7; every relative period of the unfolded surface X_rho is alpha*u + rho*beta*w with alpha, beta in
  Z[zeta_14] = Z[zeta_7] (side images under the dihedral group; opposite sides are parallel). A perpendicular-class
  vertex-to-vertex connection in direction i*zeta_14^m' has holonomy in i*R*zeta_14^m'; dividing by zeta_14^m' (a unit of
  Q(zeta_7)) gives Re(alpha') + rho*Re(beta'w') = 0 with both real parts in K = Q(cos 2pi/7) (degree 3). Either both
  vanish (the connection's direction equation holds for EVERY rho — not an isolated realisation) or rho in K.
  Free area at an ISOLATED rho needs a pair realised there with non-zero slope in rho (§s928 (4)c, audit 1-10), so
  ISOLATED FREE RHO ⊂ K.
  Predictions: (i) R = 1 at every rho outside K (the control group C below: quadratic, other-cyclotomic-cubic,
  degree-6 Q(zeta_28)^+, transcendental) — this CAN fail: a single R < 1 there refutes the argument or the
  isolation claim; (ii) some K-irrationals carry free area (else the right field is Q, and the argument is too weak);
  (iii) not every rational is free (217/200 already is not: `data/scratch/s929/para_ctrl.json`).
  Could have come out otherwise: (i) R < 1 off K; (ii) every K-irrational R = 1 (then a sharper condition puts the
  free set inside Q).
  PRIOR ART: §s928 (4)c (half-turn ⇒ signed relations identical; isolated free ratios; free at every small-denominator
  rational in [0.5, 1.3]); §s929 control (13/14 flagged t* free in [1.05, 1.15]; the bisected vertex hits are rationals
  ⊕ one non-rational 1.05504…); §s929 witness (2,4,5,7)/9 t* in Q(cos 2pi/9) (the same field statement, unremarked);
  `rulings.py --grep parallelogram` → [NCYL-720], [LIT-059] (other questions); grep *trace field*, *Q(cos* near rho → none.
  DATA: `data/scratch/s929/para_ctrl.json` (45 rows, window [1.05, 1.15]); `data_index.py --grep parallelogram` → none.
Output: data/s1079_para_field.json.  Run from the repo root with the project PYTHONPATH.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = odd_polygons/)
import json

import mpmath as mp

from poly_slots import Poly
from area_test import row

mp.mp.dps = 60
A, N = [5, 2, 5, 2], 7


def groups():
    c1, c2, c3 = (2 * mp.cos(2 * mp.pi * j / 7) for j in (1, 2, 3))
    K = {'c1': c1, '-2c2': -2 * c2, '1+c2': 1 + c2, 'c1-1/5': c1 - mp.mpf(1) / 5, '(1+c1)/2': (1 + c1) / 2,
         'c1+c2': c1 + c2, '-c3/2': -c3 / 2, '(c1-c2)/2': (c1 - c2) / 2, 'c1^2-1/2': c1 ** 2 - mp.mpf(1) / 2,
         '(2c1+c2)/2': (2 * c1 + c2) / 2, '(5+3c1)/8': (5 + 3 * c1) / 8, '1/c1': 1 / c1, '-1/c3*2': -2 / c3,
         '(3+c2)/3': (3 + c2) / 3}
    C = {'sqrt2*3/4': mp.sqrt(2) * 3 / 4, 'sqrt3-0.7': mp.sqrt(3) - mp.mpf('0.7'), 'pi/3': mp.pi / 3,
         '2cos(pi/14)/1.8': 2 * mp.cos(mp.pi / 14) / mp.mpf('1.8'), '2cos(2pi/9)-1/2': 2 * mp.cos(2 * mp.pi / 9) - mp.mpf(1) / 2,
         'phi-1/2': (1 + mp.sqrt(5)) / 2 - mp.mpf(1) / 2, '2^(1/3)-1/5': mp.cbrt(2) - mp.mpf(1) / 5,
         'c1/2+sqrt2/4': c1 / 2 + mp.sqrt(2) / 4, 'e/2.5': mp.e / mp.mpf('2.5')}
    Q = {s: mp.mpf(mp.fraction(*map(int, s.split('/')))) for s in
         ['217/200', '101/97', '89/83', '113/100', '7/6', '13/12', '31/29', '5/4', '4/5', '3/4', '2/3', '1/1', '11/10',
          '23/21', '57/53', '151/139', '6/5', '9/10', '17/16', '211/199']}
    # AMENDED s1079 after the first 43 rows: on Q every row fits `free <=> |p - q| <= 3` (rho = p/q lowest terms), 1 - R
    # depending on d = |p - q| alone. Q2 tests it far from rho = 1 and at large q (written before Q2 was run).
    Q2 = {s: mp.mpf(mp.fraction(*map(int, s.split('/')))) for s in
          ['2/1', '3/1', '4/1', '5/1', '1/2', '1/3', '1/4', '1/5', '3/2', '5/2', '7/2', '4/3', '5/3', '7/3', '8/5', '9/5',
           '11/7', '13/9', '1001/1000', '201/199', '203/200', '1003/1000', '7/4', '10/7', '11/8', '13/10']}
    return {'K': K, 'C': C, 'Q': Q, 'Q2': Q2}


def exact_sweep(pmax=30, other_N=15, pq_other=12):
    """AMENDED s1079 (after the area-test rows): the law re-checked on `engine/flow_poly.py`'s EXACT decomposition —
    every coprime p/q <= pmax for (5,2,5,2)/7, three K-irrationals, and every odd-N parallelogram (a, N-a, a, N-a),
    a > N/2, N <= other_N, at p/q <= pq_other (free-cylinder count, CP, free transversal mass per d = |p - q|)."""
    import math
    from flow_poly import PolyT, perp_dirs_poly, mplus_poly

    def verdict(a, n, L):
        P = PolyT(a, n, L * 2)
        rs = [mplus_poly(P, j, cap=20000) for j in sorted(set(perp_dirs_poly(P)))]
        return {'nfree': sum(r['nfree'] for r in rs), 'cp': all(r['cp'] for r in rs),
                'other': sorted({k for r in rs for k in r['other_kinds']}),
                'mass': sorted({round(m, 9) for r in rs for m in r['free_mass']})}
    out = []
    for p in range(1, pmax + 1):
        for q in range(1, pmax + 1):
            if math.gcd(p, q) == 1:
                out.append(dict(a=A, N=N, p=p, q=q, d=abs(p - q), **verdict(A, N, [{0: q}, {0: p}])))
    for name, Lw in [('c1', {4: 1, 24: 1}), ('1+c2', {0: 1, 8: 1, 20: 1}), ('c1+c2', {4: 1, 24: 1, 8: 1, 20: 1})]:
        out.append(dict(a=A, N=N, name=name, **verdict(A, N, [{0: 1}, Lw])))
    for n in range(3, other_N + 1, 2):
        for a in range(n // 2 + 1, n):
            if math.gcd(a, n) == 1:
                for p in range(1, pq_other + 1):
                    for q in range(1, pq_other + 1):
                        if math.gcd(p, q) == 1:
                            out.append(dict(a=[a, n - a, a, n - a], N=n, p=p, q=q, d=abs(p - q),
                                            **verdict([a, n - a, a, n - a], n, [{0: q}, {0: p}])))
    return out


def main(cap=20000):
    rows = []
    for g, vals in groups().items():
        for name, rho in vals.items():
            P = Poly(A, N, lengths=[mp.mpf(1), rho, mp.mpf(1), rho])
            for r in row(f'{g} {name}', P, cap=cap):
                r.update(group=g, name=name, rho=mp.nstr(rho, 40))
                rows.append(r)
                print(f"{g} {name:18s} rho={mp.nstr(rho, 10):12s} p={r['p']} s'={r['sprime']} "
                      f"cap={r['branch_capped']} 1-R={r['one_minus_R']:+.4e} "
                      f"pairs={[round(x, 3) for x in r['pair_lengths']]}", flush=True)
    ex = exact_sweep()
    bad = [r for r in ex if r['N'] == 7 and r['a'] == A and 'd' in r and (r['nfree'] > 0) != (r['d'] <= 3)]
    print(f"exact: {len(ex)} rows; (5,2,5,2)/7 law mismatches: {len(bad)}; K-irrational free: "
          f"{[r['name'] for r in ex if 'name' in r and r['nfree']]}; non-CP: "
          f"{sorted({(tuple(r['a']), r['N'], r.get('p'), r.get('q')) for r in ex if not r['cp']})}")
    json.dump({'area_test': rows, 'exact': ex}, open('data/s1079_para_field.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
