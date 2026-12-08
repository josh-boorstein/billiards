"""[Deposit] Table A.3 row 4, Remark 5.3: the ear as a billiard table, completely periodic. Paper: "Non-periodic perpendicular billiards in rational polygons of every odd denominator N >= 15". Research name: probes/s1078_ear_billiard_cp.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under odd_polygons/) and this paragraph. Run through run_all.py; the usage lines below are the research repo's. Bracketed IDs and section marks (§sNNN) refer to the project's internal ledgers.

s1078 keeper (paper O referee B, B3): is Theorem C's failure INHERITED FROM THE EAR?

The ear E = V0V1V2 of S1(m; x) at x = a pi/N has angles (N - 6ma, 8ma, N - 2ma) pi/2N, a triangle of even denominator
2N/gcd(m, N). In S1 its third side V0V2 returns a path at the MIRROR POINT u -> |V0V2| - u (paper O Lemma `lem:mirror`); in E's own
billiard V0V2 is a mirror (u -> u). Question: is E's billiard completely periodic in Theorem C's direction i e^{i(3m-2)x}
(same frame: V0V1 on the positive real axis, counter-clockwise)?
Measured (s1078): YES on every row — 54 ears, (m, a) = (1,1) N 15..49, (2,1) N 29..63, (1,2) N 29..49, (3,1) N 43..61 (N odd,
gcd(a, N) = 1, gcd(m, N) = 1 so the denominator is 2N; four rows with 3 | gcd skipped), each ALL cylinders (N + 1 of them).
CONTROL (fires): the quadrilateral S1(m; pi/N) itself (a = 1 rows, s946's builder) has no_periodic components on every row.
Could have come out otherwise: any ear row with a no_periodic / undetermined component.
PRIOR ART: general_triangles.md §s1076 (the mirror-point base; grep "billiard in the ear", "true mirror", "not the billiard" -> none);
  Remark `rem:fold` / [POLY-FOLD-ODD] (failures inherited from an even-denominator triangle by a reflection tiling); rulings.py --grep ear -> none relevant.
DATA: data_index.py not consulted beyond s946's onset census (data/s946_apex_census.json: quadrilaterals only, no ear rows) -> none.
Output: data/s1078_ear_cp.json. Runtime ~3 min (one flow_poly decomposition per row, two for a = 1).
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1078_ear_billiard_cp.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = odd_polygons/)
import json, math
import flow_poly as FP
import diagonal_census as DC

GRID = [(1, 1, range(15, 50, 2)), (2, 1, range(29, 64, 2)), (1, 2, range(29, 50, 2)), (3, 1, range(43, 64, 2))]


def ear(m, a, N):
    abc = (N - 6 * m * a, 8 * m * a, N - 2 * m * a)
    if math.gcd(math.gcd(*abc), 2 * N) != 1:
        return None, abc
    return FP.PolyT(list(abc), 2 * N, [FP.sin_mono(abc[(k + 2) % 3], 2 * N) for k in range(3)]), abc


def main():
    rows, bad = [], 0
    for m, a, Ns in GRID:
        for N in Ns:
            if math.gcd(a, N) != 1:
                continue
            E, abc = ear(m, a, N)
            if E is None:
                rows.append({'m': m, 'a': a, 'N': N, 'skip': 'reducible'}); continue
            j = 2 * N + 4 * (3 * m - 2) * a          # i e^{i(3m-2)a pi/N}, units pi/(2d), d = 2N
            cE = FP.decompose_poly(E, j, cap=20000)['counts']
            cQ = None
            if a == 1:
                DC.N_CUR = N
                P = DC.quad(N, N - 6 * m, 4 * m, N - 2 * m, N - 2, 2, N - 2)
                cQ = FP.decompose_poly(P, FP.perp_dirs_poly(P)[0], cap=20000)['counts']
            ear_cp = set(cE) == {'cylinder'}
            ctl = cQ is None or cQ.get('no_periodic', 0) + cQ.get('undetermined', 0) > 0
            bad += (not ear_cp) + (not ctl)
            rows.append({'m': m, 'a': a, 'N': N, 'ear': abc, 'den': 2 * N, 'j': j, 'ear_counts': cE, 'quad_counts': cQ})
            print(m, a, N, abc, cE, '| quad', cQ, flush=True)
    n = sum('ear_counts' in r for r in rows)
    print('ears', n, 'all CP' if bad == 0 else f'FAIL {bad}')
    json.dump({'rows': rows, 'n_ears': n, 'fail': bad}, open('data/s1078_ear_cp.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
