"""[Deposit] New (a thin driver over op_checks.py mode B; no research counterpart). Section 5, "Where they lie", the second search, and
Section 1 ("with more beams there are also some with G > 1/2 in panels 3, 5 and 10"). Paper: "Irrational right triangles with finitely
many perpendicular beams".

  (1) The search. The roots of the height relations h_v = 1/2, h_v + h_w = 1, h_v = h_w (coincidence_census.py, research
      probes/s973_coincidence_census.py, record data/s973_coincidence_census_K20.json) and h_v + h_w = 0, h_v - h_w = +-1
      (census_ext.py, research probes/s976_census_ext.py, record data/s976_census_ext_K20.json), over the vertices R_k, 1 <= k <= K,
      and A_{2k+1}, 0 <= k <= K, at K = 20, each root traced in floating point (coincidence_census.test). The shipped records keep the
      float-finite rows (run_all.py --sweep recomputes both searches in full). Read here: the float-finite roots with m >= 3, G > 1/2.
  (2) op_checks.run_B(), the research keeper's mode B: the s976 rows re-certified exactly (exact_partition.certify at the minimal
      polynomial of sigma read off the coincidence tag), the s973 row in panel 3 re-certified as its control, and the s973 exact
      certificates read from data/s973_coincidence_census_K20_certified_hardened.json (research: exact_partition.py census with
      HARDENED_TAG set; --sweep recomputes it).
  (3) The one s973 point that run_B reads from the hardened record without re-certifying it (panel 5) is re-certified here, by
      the same steps as run_B's loop (minimal polynomial from the tag, the root at 130 digits, exact_partition.certify).
Checks against the paper: exactly four float-finite points with G > 1/2 in panels m >= 3, in panels 3, 3, 5, 10 with n(alpha) = 16, 18,
12, 32 and G = 0.8035, 0.8150, 0.7896, 0.7480; all four certified exactly, at units, irrational. Output: data/second_search.json.
Usage: python second_search.py   (after op_checks.py's inputs are in data/)
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
import math

import sympy as sp
from mpmath import mp, mpf

import exact_partition as X
import op_checks as OC

PAPER = [(3, 16, '0.8035'), (3, 18, '0.8150'), (5, 12, '0.7896'), (10, 32, '0.7480')]


def certify_row(r):
    """run_B's loop body for one float-finite coincidence row (op_checks.run_B, the 's976' branch)."""
    x = r['x']; m = math.floor(1 / x); G = 1 / x - m
    co, tag = X.minpoly_at(r['tags'], r['sigma1'])
    row = dict(src='s973 (re-certified here)', x=x, m=m, G=G, n_float=r['n9'], tags=r['tags'], minpoly=co, from_tag=tag)
    row.update(X.arith(co, r['sigma1']))
    mp.dps = 130
    P = sum(sp.Integer(c) * OC.S ** (len(co) - 1 - i) for i, c in enumerate(co))
    sig = min([z for z in sp.Poly(P, OC.S).nroots(n=130, maxsteps=1000) if z.is_real], key=lambda z: abs(float(z) - r['sigma1']))
    c = X.certify(P, mpf(str(sig)), [0.5 * (b[0] + b[1]) for b in r['branches']], verbose=False)
    mp.dps = 40
    row.update(certified=bool(c['CERTIFIED']), n=len(c['branches']), sign_margin=c['sign_margin'])
    return row


def main():
    ok = []
    # (1) the search's float-finite points above 1/2 in panels >= 3
    found = []
    Ks = []
    for name in ('data/s973_coincidence_census_K20.json', 'data/s976_census_ext_K20.json'):
        d = json.load(open(name))
        Ks.append(d['K'])
        for r in d['rows']:
            if not r.get('finite'):
                continue
            m = math.floor(1 / r['x'])
            if m >= 3 and 1 / r['x'] - m > 0.5:
                found.append((name, r))
    ok.append((f'second search: K = {Ks} (k <= 20), relation types T1-T3 (s973) and T4, T5 (s976); float-finite roots with G > 1/2 '
               f'in panels m >= 3: {len(found)}, at m = {sorted(math.floor(1 / r["x"]) for _, r in found)}',
               Ks == [20, 20] and len(found) == 4))
    # (2) the research keeper's mode B
    rows = OC.run_B()
    # (3) the panel-5 point, re-certified
    s973 = [r for n, r in found if 's973' in n]
    recert = {round(r['x'], 9) for r in rows if r['src'] in ('s976', 's973 control')}
    extra = [certify_row(r) for r in s973 if round(r['x'], 9) not in recert]
    for r in extra:
        print({k: r[k] for k in ('src', 'x', 'm', 'G', 'n', 'certified', 'unit', 'irrational', 'minpoly')}, flush=True)
    exact = [r for r in rows if r['src'] in ('s976', 's973 control')] + extra
    pts = sorted(exact, key=lambda r: (r['m'], r['n']))
    got = [(r['m'], r['n'], f'{r["G"]:.4f}') for r in pts]
    ok.append((f'exact certificates (op_checks.run_B, and the panel-5 point here): (panel, n, G) = {got} (paper: {PAPER})', got == PAPER))
    ok.append((f'all four certified exactly, sigma a unit, alpha/pi irrational: certified {[r["certified"] for r in pts]}, unit '
               f'{[r["unit"] for r in pts]}, irrational {[r["irrational"] for r in pts]}',
               all(r['certified'] and r['unit'] and r['irrational'] for r in pts)))
    hard = {round(r['x'], 9): r for r in rows if r['src'] == 's973 hardened'}
    agree = all(round(r['x'], 9) in hard and hard[round(r['x'], 9)]['n'] == r['n'] and hard[round(r['x'], 9)]['minpoly'] == r['minpoly']
                for r in pts if 's973' in r['src'])
    ok.append(('the two s973 points re-certified (panel 3, n = 16; panel 5, n = 12) agree with the hardened research certificates '
               '(n, minimal polynomial)', agree))
    ok.append((f'every one has more than six beams (paper: "the points known there all have more than six beams"): n = '
               f'{[r["n"] for r in pts]}', all(r['n'] > 6 for r in pts)))
    json.dump(dict(search=[dict(src=n, x=r['x'], tags=r['tags'], n9=r['n9']) for n, r in found], keeper_B=rows, recertified_here=extra),
              open('data/second_search.json', 'w'), indent=1, default=str)
    for label, c in ok:
        print(f'  [{"ok" if c else "FAIL"}] {label}', flush=True)
    print('ALL OK' if all(c for _, c in ok) else 'FAILED')


if __name__ == '__main__':
    main()
