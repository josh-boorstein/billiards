"""[Deposit] Table A.3 row 12, Problem 4: the apex census (S2(m), m = 2, 3, to N = 51). Paper: "Non-periodic perpendicular billiards in rational polygons of every odd denominator N >= 15". Research name: probes/s946_apex_census.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under odd_polygons/) and this paragraph. Run through run_all.py; the usage lines below are the research repo's. Bracketed IDs and section marks (§sNNN) refer to the project's internal ledgers.

s946 keeper (queue s941-b, reverse direction): impose Π_N's slit MECHANISM as an equation in the shape — the
isosceles condition — and census the resulting odd-N quadrilaterals for non-CP.

Π_N = (N−4, 4, N−2, 2)/N is the isosceles triangle with apex 2π/N at V3 (legs equal: |V2V3| = |V3V0|) glued along its base to a
rational triangle; its slit (loop = 2-chain) comes from the regular chord fan at the apex (§s933 (4)(a), §s941, [NCYL-728]).
At fixed angles a quadrilateral has one shape parameter t, and |V2V3| = |V3V0| is ONE affine equation in t: so the
fan-imposed shapes are exactly s933's diagonal-census shapes with T₂ isosceles (y = y′ = N − a3, apex 2·a3 half-units).
The full census stopped at N = 17 (`data/s933_diagonal_census.json`: asymmetric non-CP only Π_15, Π_17); this sub-census
reaches larger N cheaply (O(N²) shapes per apex).
PRE-REGISTERED (s946, before any row): at every odd N in range and apex a3 ∈ APEXES, list the non-CP shapes; PREDICTION:
the asymmetric non-CP shapes at apex a3 = 2 are Π_N's (one per N ≥ 15, [POLY-ASYM-NONCP]) plus possibly others; at other
apexes, unknown. Could have come out otherwise: Π_N missing (instrument failure) — Π_N is the positive control at every
N ≥ 15; extra rows are the finding (isolated by construction: each is the root of the isosceles equation in its family).
PRIOR ART: §s933 (4) census (N ≤ 17, all T₂); §s933 (4)(c) regular pieces, (d) inscribed quadrilaterals (N ≤ 41);
[POLY-ASYM-NONCP] (Π_N to N = 101); §s933 (3) Lemma A (a free shape is an accumulation point of walls — why the s929
wall-bisection scanner cannot see Π_15: checked s946, `data/scratch/s946/pi15_at.py`, 10 vertex prongs at t0, none at
t0 ± 1e-20); `rulings.py --grep` isosceles apex, fan → [NCYL-728] (triangles only).
DATA: data/s933_diagonal_census.json (N ≤ 17; reproduced on the apex sub-family as a check).
Output: data/s946_apex_census.json.  Usage: python probes/s946_apex_census.py NMIN NMAX [apex,apex,...]
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = odd_polygons/)
import json
import math
import sys
import time

import flow_poly as FP
import diagonal_census as DC


def census(N, apexes):
    DC.N_CUR = N
    rows, seen = [], set()
    for a3 in apexes:
        y = yp = N - a3
        for a1 in range(1, N):
            for x in range(1, 2 * N - 2 * a1):
                xp = 2 * N - 2 * a1 - x
                if (x + y) % 2 or (xp + yp) % 2 or x + y >= 2 * N or xp + yp >= 2 * N:
                    continue
                ang = [(x + y) // 2, a1, (xp + yp) // 2, a3]
                if math.gcd(math.gcd(*ang), N) != 1:
                    continue
                key = min((x, a1, xp, y, a3, yp), (xp, a1, x, yp, a3, y))
                if key in seen:
                    continue
                seen.add(key)
                P = DC.quad(N, x, a1, xp, y, a3, yp)
                r = FP.decompose_poly(P, FP.perp_dirs_poly(P)[0], cap=20000)
                bad = r['counts'].get('no_periodic', 0) + r['counts'].get('undetermined', 0)
                rows.append({'key': key, 'angles': ang, 'mirror_free': DC.mirror_free(x, a1, xp, y, a3, yp),
                             'counts': r['counts'], 'bad': bad})
    return rows


def main():
    NMIN, NMAX = int(sys.argv[1]), int(sys.argv[2])
    apexes = [int(a) for a in sys.argv[3].split(',')] if len(sys.argv) > 3 else [1, 2, 3, 4]
    path = 'data/s946_apex_census.json'
    try:
        out = json.load(open(path))
    except FileNotFoundError:
        out = {}
    t = time.time()
    for N in range(NMIN, NMAX + 1, 2):
        rows = census(N, apexes)
        nb = [r for r in rows if r['bad']]
        pi = [r for r in nb if r['angles'] == [N - 4, 4, N - 2, 2] or r['angles'] == [N - 2, 4, N - 4, 2]]
        if N >= 15 and 2 in apexes:
            assert pi, ('control: Π_N missing', N)
        out[str(N)] = {'apexes': apexes, 'shapes': len(rows), 'nonCP': len(nb),
                       'nonCP_mirror_free': sum(r['mirror_free'] for r in nb), 'nonCP_rows': nb,
                       'secs': round(time.time() - t)}
        extra = [(r['angles'], r['key'], r['mirror_free'], r['counts']) for r in nb if r not in pi]
        print(f"N={N}: {len(rows)} shapes, non-CP {len(nb)} (Π_N {len(pi)}); other non-CP: {extra}  [{time.time() - t:.0f}s]",
              flush=True)
        json.dump(out, open(path, 'w'), indent=1)


if __name__ == '__main__':
    main()
