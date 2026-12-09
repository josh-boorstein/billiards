"""[Deposit] New (a thin driver over unit_census.py's record and exact_partition.certify; it replaces the research scratch driver
data/scratch/s976/unit_classify.py, without that driver's labelling of each point by the census it was already known from). Open
problem 2 (Section 6), "Which units are finite?": "among the 1371 irrational angles at which sigma is a unit with minimal polynomial
of degree at most 3 and coefficients of absolute value at most 6 (0.05 < sigma < 3.95), a floating-point trace of the leg finds
n(alpha) < oo at only 12, all certified exactly, and leaves unresolved pieces at every other". Paper: "Irrational right triangles
with finitely many perpendicular beams".

Reads data/s976_unit_census_D3_H6.json (written by `python unit_census.py 3 6 2`, research probes/s976_unit_census.py; shipped as
the research record, recomputed by run_all.py --sweep). Its float test is coincidence_census.test: a trace at eps = 1e-6, then at
1e-9 for the points with no capped piece; 'finite' := no capped piece and the same branch count at both. Checks: the box (D = 3,
H = 6) and its 1371 roots; 12 finite; every other one with a capped (unresolved) piece at eps = 1e-6 or 1e-9. Then each of the 12 is
certified exactly here (exact_partition.certify at the root of its minimal polynomial, 130 digits, seeds the float branches'
midpoints, as the research driver did) and compared with the research certificates data/s976_unit_census_D3_H6_certified.json
(n, CERTIFIED). Output: data/unit_census_certified.json.
Usage: python unit_certify.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json

import sympy as sp
from mpmath import mpf

import exact_partition as X


def main():
    U = json.load(open('data/s976_unit_census_D3_H6.json'))
    rows = U['rows']
    fin = sorted([r for r in rows if r['finite']], key=lambda r: r['x'])
    other = [r for r in rows if not r['finite']]
    c6 = sum(1 for r in other if r['c6'] > 0)
    c9 = sum(1 for r in other if r['c6'] == 0 and (r.get('c9') or 0) > 0)
    ok = [(f'Open problem 2: the box D = {U["D"]}, H = {U["H"]}: {len(rows)} irrational unit roots traced (of {U["n"]}); {len(fin)} with '
           f'n(alpha) < oo in floating point; the other {len(other)} with an unresolved (capped) piece, {c6} at eps = 1e-6 and {c9} at '
           '1e-9 (paper: 1371; 12; every other)',
           (U['D'], U['H']) == (3, 6) and len(rows) == U['n'] == U['done'] == 1371 and len(fin) == 12 and c6 + c9 == len(other) == 1359)]
    rec = {round(r['x'], 9): r for r in json.load(open('data/s976_unit_census_D3_H6_certified.json'))}
    out = []
    for r in fin:
        co = r['minpoly']
        m = sum(sp.Integer(c) * X.S ** (len(co) - 1 - i) for i, c in enumerate(co))
        sig = min([z for z in sp.Poly(m, X.S).nroots(n=130) if z.is_real], key=lambda z: abs(float(z) - r['sigma1']))
        c = X.certify(m, mpf(str(sig)), [0.5 * (b[0] + b[1]) for b in r['branches']], verbose=False)
        o = dict(x=r['x'], minpoly=co, n_float=r['n9'], n=len(c['branches']), CERTIFIED=bool(c['CERTIFIED']), margin=c['sign_margin'],
                 unit=abs(co[-1]) == 1, irrational=X.arith(co, r['sigma1'])['irrational'])
        out.append(o)
        print(o, flush=True)
    json.dump(out, open('data/unit_census_certified.json', 'w'), indent=1, default=str)
    agree = all(round(o['x'], 9) in rec and rec[round(o['x'], 9)]['n'] == o['n'] and rec[round(o['x'], 9)]['CERTIFIED'] for o in out)
    ok.append((f'the 12 certified exactly: {sum(o["CERTIFIED"] for o in out)}/12, n = {[o["n"] for o in out]} (equal to the float count at '
               f'{sum(o["n"] == o["n_float"] for o in out)}), units and irrational at all; agrees with the research certificates',
               all(o['CERTIFIED'] and o['n'] == o['n_float'] and o['unit'] and o['irrational'] for o in out) and len(out) == 12 and agree))
    for label, c in ok:
        print(f'  [{"ok" if c else "FAIL"}] {label}', flush=True)
    print('ALL OK' if all(c for _, c in ok) else 'FAILED')


if __name__ == '__main__':
    main()
