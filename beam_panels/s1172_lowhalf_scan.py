"""[Deposit] CNT, Section 1 (the lower half e in (0, 1), measured) and Section 6 item 5. Run by run_count.py. Paper: CNT =
"Perpendicular beams in right triangles: for all but countably many acute angles between pi/(2m + 2) and pi/(2m + 1), exactly m
beams stay in the first pair of levels" (in preparation).
Research name: probes/s1172_lowhalf_scan.py, copied verbatim except the import of _setup and this paragraph.

s1172 keeper (tgcount referee B, row B10): first look at the staying beams on the lower half e in (0, 1) of a panel.

PRE-REGISTERED (first look, descriptive). In tgcount's own window system (Lemma lem:window, the gates of Lemma lem:gate:
a_0 = 0, b_0 = r(e) = e for e < 1), trace leg launches s in (0, 1) through pair 0 -- reflections alternately in the
admissible windows of the lattices e + 2N and 2N -- until the exit: at gate 0 (the return: a STAYING launch) or at gate e
(passes to pair 1: a LEAK). Cells = runs of constant window word on a grid; report per (m, e) the number of cells n_P, of
staying cells n_S, and of leak cells, on two grids (N, 4N) for stability. Could come out otherwise: n_S could be a constant
(e.g. m, as on the upper half) -- the prior work predicts only n_P = m + 2 - n_Q in [2, m + 1] with no formula.
PRIOR ART: cf_width_laws.md §s681b (G < 1/2 first pair = room 0 transit map on the leg-launch arc, n_P = a1 + 2 - n_Q <= a1 + 1,
  n_P runs 2..a1+1; the T_G count does not transfer, [CPRIME-025]); §s682 (3) (room 0 at G < 1/2: fold iff u < b_0, the up part
  runs through the walk M(F, -L)); dictionary x = 1/(a1 + G), alpha = pi x / 2 => m = a1, e = 2G. Fold/leak split of n_P: not
  stored (s681 counts() returns n_P, n_Q only).
DATA: data/s681_firstpair.json (n_P, n_Q at a1 in {8,16,32,64}, G in (1/4, 1/2); no fold/leak split); data_index.py --grep fold
  -> none for this object.
RESULT (s1172): n_S = n_P - 1 at all 70 points (exactly ONE leak cell); n_P = 2 for e < 1/2 at every m, irregular above
  (m = 8: 3, 8, 3, 4, 7 at e = 0.55 .. 0.95); 69/70 grid-stable, the 70th (m = 8, e = 0.65) confirmed at N = 64000 (8 cells).
  Agrees with §s681b's range 2..a1+1. Grid counts: a cell narrower than 1/N can be missed.
s1173 (deposit): main() re-runs the grid-unstable points at N = 64000 (done inline in s1172) and prints a SUMMARY line.
Output: data/s1172_lowhalf_scan.json.  Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1172_lowhalf_scan.py
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import json
import math


def system(m, e):
    a = math.pi / (2 * m + e)
    U = lambda x: math.sin(x * a) / math.sin(a)
    def wins(g):                                   # admissible windows of the lattice g + 2N: (lo, hi, centre, label)
        out, h = [], 0
        while (g + 2 * h) * a < math.pi / 2:
            l = g + 2 * h
            out.append((U(l - 1), U(l + 1), U(l + 1) + U(l - 1), l))
            h += 1
        return out
    return wins(e), wins(0.0)


def trace(WB, WA, s, cap=200000):
    """Launch s: arrival at a = 0; feed to lattice b = e + 2N, then a = 2N, ... Returns (word, exit) or None."""
    p, lat, word = s, 'B', []
    for _ in range(cap):
        W = WB if lat == 'B' else WA
        w = next(((lo, hi, c, l) for lo, hi, c, l in W if lo < p < hi), None)
        if w is None:
            return None                            # above the top (should not happen) or on a partition point
        p = w[2] - p
        word.append((lat, round(w[3], 9)))
        if p <= 0:
            return tuple(word), ('return' if lat == 'A' else 'leak')
        lat = 'A' if lat == 'B' else 'B'
    return None


def count(m, e, N):
    WB, WA = system(m, e)
    cells, prev, kinds = 0, None, {'return': 0, 'leak': 0}
    for i in range(N):
        s = (i + 0.5) / N
        r = trace(WB, WA, s)
        if r is None:
            prev = None
            continue
        if r != prev:
            cells += 1
            kinds[r[1]] += 1
        prev = r
    return cells, kinds['return'], kinds['leak']


def main():
    rows = []
    for m in range(2, 9):
        for e in [0.05 + 0.1 * i for i in range(10)]:
            c1 = count(m, e, 4000)
            c2 = count(m, e, 16000)
            rows.append({'m': m, 'e': round(e, 3), 'N4000': c1, 'N16000': c2, 'stable': c1 == c2})
        line = ' '.join(f"{r['N16000'][1]}/{r['N16000'][0]}{'' if r['stable'] else '*'}" for r in rows if r['m'] == m)
        print(f"m={m}: staying/total per e=0.05..0.95:  {line}")
    # s1173 (deposit): the grid-unstable points re-run at N = 64000 (only those; was done inline in s1172), and the summary
    for r in rows:
        if not r['stable']:
            r['N64000'] = count(r['m'], r['e'], 64000)
            r['confirmed'] = r['N64000'] == r['N16000']
            print(f"  unstable at N = 4000: m={r['m']} e={r['e']}: N=4000 {r['N4000'][0]}, N=16000 {r['N16000'][0]}, "
                  f"N=64000 {r['N64000'][0]} cells (64000 = 16000: {r['confirmed']})")
    st = sum(r['stable'] for r in rows)
    one_leak = all(r['N16000'][2] == 1 and r['N16000'][1] == r['N16000'][0] - 1 for r in rows)
    print(f"SUMMARY: {len(rows)} points, N = 4000 and 16000 agree at {st}; every unstable point confirmed at 64000: "
          f"{all(r.get('confirmed', True) for r in rows)}; exactly one leak cell at every point: {one_leak}")
    json.dump(rows, open('data/s1172_lowhalf_scan.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
