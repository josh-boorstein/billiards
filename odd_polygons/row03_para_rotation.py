"""[Deposit] Table A.3 row 3, Proposition 4.3: the rotation closed forms against the sweep. Paper: "Non-periodic perpendicular billiards in rational polygons of every odd denominator N >= 15". Research name: probes/s1079_para_rotation.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under odd_polygons/) and this paragraph. Run through run_all.py; the usage lines below are the research repo's. Bracketed IDs and section marks (§sNNN) refer to the project's internal ledgers.

s1079 keeper (queue `s1077-a`): the rotation model for (5,2,5,2)/7 — checks of the hand proof (§s1079 (2)).

Not a pre-registered test: it checks the closed forms of a hand proof against the exact rows of `s1079_para_field.py`.
  kappa = sin(pi/14)/sin(5pi/14) (oblique slope of the bisector's reflections); delta = (1 - kappa)/kappa
  = 2cos(pi/7) + 2cos(2pi/7); free iff rho = p/q with d = |p - q| < delta; free transversal mass ratio
  m(d)/m(0) = 1 - d/delta; area fraction 1 - R = (1 - kappa)(3 + kappa)/7 * (1 - d/delta); window constants (segment lengths in oblique units, law of sines Ds/Dt = sin(A - phi)/sin(phi), A = 5pi/7).
NOT checked here: periods 2(p + q) and cylinder counts (scratch data/scratch/s1079/cyl.py, audit s1079 R28); `exact_rows`
counts 555 distinct rows plus 91 duplicates from the N <= 15 sweep.
Input: data/s1079_para_field.json.  Output: data/s1079_para_rotation.json.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = odd_polygons/)
import json
import mpmath as mp

mp.mp.dps = 40
pi = mp.pi
kappa = mp.sin(pi / 14) / mp.sin(5 * pi / 14)
delta = (1 - kappa) / kappa
A = 5 * pi / 7


def slope(k):          # Ds/Dt of direction k*pi/14 in oblique (s along u, t along w-hat) coordinates
    phi = k * pi / 14
    return mp.sin(A - phi) / mp.sin(phi)


def main():
    out = {'kappa': mp.nstr(kappa, 20), 'delta': mp.nstr(delta, 20),
           'delta_vs_2cos': mp.nstr(delta - 2 * mp.cos(pi / 7) - 2 * mp.cos(2 * pi / 7), 3),
           'kappa_vs_2cos-1': mp.nstr(kappa - (2 * mp.cos(2 * pi / 7) - 1), 3),
           'R0': mp.nstr((1 - kappa) * (3 + kappa) / 7, 20),
           'slopes': {k: mp.nstr(slope(k), 12) for k in (3, 5, 7, 11, 13, 15)},
           'window': [mp.nstr(mp.cos(2 * pi / 7), 12), mp.nstr(1 / mp.cos(2 * pi / 7), 12)]}
    D = json.load(open('data/s1079_para_field.json'))
    R0 = (1 - kappa) * (3 + kappa) / 7
    worst_area = 0
    for r in D['area_test']:
        if r['group'] not in ('Q', 'Q2'):
            continue
        p, q = map(int, r['name'].split('/'))
        d = abs(p - q)
        pred = R0 * (1 - d / delta) if d < delta else 0
        worst_area = max(worst_area, abs(mp.mpf(1) - mp.mpf(r['R']) - pred))
    ex = [r for r in D['exact'] if r['N'] == 7 and r['a'] == [5, 2, 5, 2] and 'd' in r]
    m0 = [r for r in ex if r['d'] == 0][0]['mass'][0]
    worst_mass, wrong = 0, []
    for r in ex:
        free = r['d'] < delta
        if free != (r['nfree'] > 0) or (free and r['nfree'] != 4):     # 2 free cylinders in each of 2 directions
            wrong.append((r['p'], r['q'], r['nfree']))
        if free and r['d'] > 0:
            worst_mass = max(worst_mass, abs(r['mass'][0] / m0 - float(1 - r['d'] / delta)))
    out.update(area_rows_max_err=mp.nstr(worst_area, 3), exact_rows=len(ex), exact_wrong=wrong,
               mass_ratio_max_err=worst_mass)
    print(json.dumps(out, indent=1))
    json.dump(out, open('data/s1079_para_rotation.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
