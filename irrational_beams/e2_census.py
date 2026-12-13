"""[Deposit] Section 7 and Table 2: e_2, exactly, at the non-degenerate in-range finite points of T_G with q <= 60 (lift_check.second_order on
limit_census.py's shapes). Paper: "Non-degenerate finite points of a limit map lift to irrational right triangles with finitely
many perpendicular beams" (in preparation). Research name: probes/s1103_e2_census.py, copied verbatim except imports (deposit
names), paths (data/ and figs/ under irrational_beams/) and this paragraph. Run through run_all.py.

s1103 — beamcorr referee B13 (a): is e2 != 0 at EVERY non-degenerate in-range finite point of T_G with q <= 60?

beamcorr's §near counts 30 non-degenerate points among the 37 in-range finite points with q <= 60 (28 strict, 3/16 and 1/16
through (H5)) and says all 30 lift by Theorem L; Theorem 1(1)'s irrationality needs e2 != 0, and the paper does not say whether a
finite point with e2 = 0 is known.  e2 is stored for the 12 points with q <= 24 (data/s979_lift.json) and proved nonzero on the class
(Theorem striplift; data/s1005_strip_lift.json, 307 class points q <= 1200); the other non-degenerate points of the q <= 60 census
have no stored e2.  This computes it, exactly, with s979's own instrument.

PRE-REGISTERED (s1103, before the run): (E1) e2 != 0 at all 28 strict non-degenerate points (s979_lift.check passes, no extra tight
constraint), by s979_lift.second_order with the gluing pair read off the check.  (E2) control: at the 12 points with q <= 24 the values
equal data/s979_lift.json's (same instrument, independent run) — 3/16 and 1/16 are taken from there (designated pair by hand, s979).
Could come out otherwise: e2 = 0 at some point (the gluing difference flat to second order) — then Theorem 1(1) gives no irrational lift
there and the paper must say so; or second_order fails (no solution: a degenerate end the check missed).
PRIOR ART: rulings.py --grep "e2 = 0" / "e_2 = 0" -> none; [NCYL-752] (the q <= 60 census, s979: lift verdicts, e2 only for the four
degenerate points that lift: 71/2048, -181/1024 at 1/16, 3/16); [NCYL-756] (e2 != 0 at all 34 ok rows of the b = 2 census); [E2-ODD],
[STRIP-LIFT] (e2 != 0 proved on the class); grep "e₂ = 0|e_2 = 0" general_triangles.md, computational_findings.md, claims.md -> none.
DATA: data/s979_limit_census_Q60.json (the 37 shapes), data/s979_lift.json (12 e2 values, q <= 24), data/s1005_strip_lift.json
(class, e2_nonzero 307/307), data/s1006_lift2.json (upper strips, e2 != 0 at the 10 L-ok rows); none holds e2 at the other q <= 60 points.
Usage: .venv/bin/python3.13 probes/s1103_e2_census.py  -> data/s1103_e2_census.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
from fractions import Fraction as Fr

import lift_check as L

OUT = 'data/e2_census.json'


def main():
    census = json.load(open('data/limit_census_Q60.json'))
    known = {}
    for r in json.load(open('data/lift_check.json')).get('second_order', []):
        known[r.get('name')] = r.get('e2')
    rows = []
    for r in census:
        G = Fr(r['G'])
        row = dict(G=r['G'], q=r['q'], nfans=r['nfans'], lift_ok=r['lift_ok'], degenerate=r['degenerate'])
        if r['lift_ok'] and not r['degenerate']:
            try:
                so = L.second_order(r['shape'], str(2 * G))
                row['e2'] = so['e2']
                row['e2_nonzero'] = so['e2'] not in (None, 'None', '0')
            except Exception as ex:
                row['error'] = str(ex)[:160]
        rows.append(row)
        print(row, flush=True)
    strict = [x for x in rows if 'e2' in x or 'error' in x]
    out = dict(n=len(rows), strict_nondeg=len(strict), e2_nonzero=sum(1 for x in strict if x.get('e2_nonzero')),
               errors=sum(1 for x in strict if 'error' in x), s979_named_e2=known, rows=rows)
    json.dump(out, open(OUT, 'w'), indent=1)
    print({k: v for k, v in out.items() if k != 'rows'})


if __name__ == '__main__':
    main()
