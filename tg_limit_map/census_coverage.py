"""[Deposit] Table 1 of III: the 154 finite points with q <= 128 sorted by region (class points of (1.1) at each scale, corners, the door, the
upper strips, not in range), and the candidates (4 | q, G < 1/2) of I, Section 6. Also imported by fig_scales_census.py. Paper
III: "The limit map of perpendicular beams in right triangles III: one continued-fraction rule for the staying finite points on
the bottom strip of every scale". Research name: probes/s1075_census_coverage.py, copied verbatim except imports (deposit names),
paths (data/ and figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1075 (referee B12, T_G I §9) — coverage of the q <= 128 finite-point census by T_G I's theorems.

Not a new measurement: it re-reads data/s1021_finite_atlas_Q128.json (probes/s1021_finite_atlas.py: every even q <= 128,
exact, cap max(200, 12q) steps; a point is listed when its closed cells tile the leg within the cap) and sorts the 154
finite points by region: class points of (eq:rule) at each scale (Theorem 2), corners xi = J(J+1) (Prop. corners), the door
(1/6, 1/4), the upper strips, the bottom strips off the rule, and the not-in-range points of (1/4, 1/2).
Also counts the candidates (4 | q, G < 1/2) so that the paper's "281 did not tile within the cap" is derived, not typed.
Usage: python probes/s1075_census_coverage.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import collections
import json
from fractions import Fraction as Fr
from math import gcd


def cf(x):
    d = []
    while True:
        a = x.numerator // x.denominator
        d.append(a)
        x -= a
        if x == 0:
            return d
        x = 1 / x


def rule(xi, c):
    t = xi - c
    if not 0 < t < 1:
        return False
    d = cf(1 / t)
    if d[-1] == 1 and len(d) > 1:
        d = d[:-2] + [d[-2] + 1]
    return len(d) % 2 == 1 and d[0] % 2 == 1 and all(a % 2 == 0 for a in d[1:])


def region(r):
    G = Fr(r['G'])
    xi = 1 / (2 * G)
    if xi == 2:
        return 'corner'
    if G > Fr(1, 4):
        if rule(xi, 1):
            assert r['inrange']
            return 'class K=-1'
        return 'bottom K=-1, not in range' if not r['inrange'] else 'bottom K=-1, in range, off the rule'
    K = 0
    while not (K + 1) * (K + 2) <= xi <= (K + 2) * (K + 3):
        K += 1
    c = (K + 2) * (K + 3) - 1
    if xi in ((K + 1) * (K + 2), (K + 2) * (K + 3)):
        return 'corner'
    if c < xi < c + 1:
        return f'class K={K}' if rule(xi, c) else f'bottom K={K}, off the rule'
    if (K + 2) ** 2 <= xi <= c:
        return f'middle K={K}'                      # Theorem 2(ii): must not occur
    if K == 0:
        return 'door' if xi < 3 else '(1/8,1/6)'
    return f'upper K={K}'


def main():
    d = json.load(open('data/finite_atlas_Q128.json'))
    rows = d['rows']
    cnt = collections.Counter(region(r) for r in rows)
    for k, v in sorted(cnt.items()):
        print(f'{v:4d}  {k}')
    assert not any(k.startswith('middle') or k == '(1/8,1/6)' for k in cnt), 'Theorem 2(ii) contradicted'
    cand = sum(1 for q in range(4, 129, 4) for p in range(1, q) if gcd(p, q) == 1 and 2 * p < q)
    covered = sum(v for k, v in cnt.items() if k.startswith('class') or k == 'corner')
    print(f'finite {len(rows)}; covered by Thm 2 / Prop. corners {covered}; candidates (4|q, G<1/2) {cand}, '
          f'not tiled within the cap {cand - len(rows)}; checked (all even q) {d["summary"]["checked"]}')


if __name__ == '__main__':
    main()
