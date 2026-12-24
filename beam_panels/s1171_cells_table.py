"""[Deposit] CNT, Table tab:cells and Section 6 item 2 (the four cells at (m, e) = (4, 1.1), exact boundaries). Run by run_count.py.
Paper: CNT = "Perpendicular beams in right triangles: for all but countably many acute angles between pi/(2m + 2) and pi/(2m + 1),
exactly m beams stay in the first pair of levels" (in preparation).
Research name: probes/s1171_cells_table.py, copied verbatim except the import of _setup and this paragraph.

s1171 keeper: tgcount Table `tab:cells` (referee A R10) -- the m cells at (m, e) = (4, 1.1), the angle of Figure fig:partitions.

Each cell boundary in I = (u_m, u_0) x {O} is the first backward entry of an interior cut (Proposition prop:cutcount (2)); along the
backward orbit every point is c - q with c = v_n = u_{n-1} + u_n, so the boundary is an explicit integer combination of u_0..u_m
(tracked exactly as an integer vector). Per cell: endpoints (exact combination and decimal), width, return time (F-steps from (s, O)
to the return, at the midpoint) and window sequence (labels: e + 2h for O_h, 2h for E_h). Check: the window sequence is constant on
the cell (tested at 9 interior points).
Output: data/s1171_cells_table.json; prints LaTeX rows.  Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1171_cells_table.py
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import json

import mpmath as mp

from s1171_countexc import System

mp.mp.dps = 40
M_, E_ = 4, mp.mpf('1.1')


def v(n):
    return {n - 1: 1, n: 1}


def sub(c, vec):
    out = dict(c)
    for n, k in vec.items():
        out[n] = out.get(n, 0) - k
    return {n: k for n, k in out.items() if k}


def num(S, vec):
    return sum(k * S.u[n] for n, k in vec.items())


def back_to_I(S, n0, st0, cap=100000):
    vec, st = {n0: 1}, st0
    m = S.m
    for _ in range(cap):
        p = num(S, vec)
        if st == 'E':
            h = next(h for h in range(S.Hc + 1) if S.u[m - h] < p < S.u[m - h - 1])
            vec, st = sub(v(m - h), vec), 'O'
        else:
            if S.u[m] < p < S.u[0]:
                vec, st = dict(vec), 'E'
            else:
                h = next(h for h in range(1, S.j + 1) if S.u[h - 1] < p < S.u[h])
                vec, st = sub(v(h), vec), 'E'
        if st == 'O' and S.u[m] < num(S, vec) < S.u[0]:
            return vec
    return None


def word(S, s, cap=100000):
    p, st, w = s, 'O', []
    for _ in range(cap):
        p, st, lab = S.F(p, st)
        if lab == ('R',):
            return w
        w.append(('e+%d' % (2 * lab[1]) if lab[1] else 'e') if lab[0] == 'O' else str(2 * lab[1]))
    return None


def fmt(vec):
    terms = []
    for n in sorted(vec):
        k = vec[n]
        t = ('u_{%d}' % n) if abs(k) == 1 else ('%d u_{%d}' % (abs(k), n))
        terms.append(('- ' if k < 0 else '+ ') + t)
    s = ' '.join(terms)
    return s[2:] if s.startswith('+ ') else '-' + s[1:]


def main():
    S = System(M_, mp.pi / (2 * M_ + E_))
    m = S.m
    cuts = [(n, 'O') for n in range(S.j + 1, m)] + [(n, 'E') for n in range(0, S.j)]
    bds = []
    for n0, st0 in cuts:
        vec = back_to_I(S, n0, st0)
        bds.append((num(S, vec), vec, n0))
    bds.sort(key=lambda t: t[0])
    ends = [(S.u[m], {m: 1}, None)] + bds + [(S.u[0], {0: 1}, None)]
    rows = []
    for i in range(len(ends) - 1):
        a, b = ends[i], ends[i + 1]
        ws = [word(S, a[0] + (b[0] - a[0]) * t / 10) for t in range(1, 10)]
        assert all(w == ws[0] for w in ws), ('word not constant on cell', i)
        w = ws[0]
        rows.append({'cell': i + 1, 'lo': fmt(a[1]), 'hi': fmt(b[1]), 'lo_val': float(a[0]), 'hi_val': float(b[0]),
                     'width': float(b[0] - a[0]), 'return_time': len(w) + 1, 'word': ' '.join(w),
                     'lo_cut': a[2], 'hi_cut': b[2]})
    json.dump(rows, open('data/s1171_cells_table.json', 'w'), indent=1)
    for r in rows:
        print(f"$C_{r['cell']}$ & ${r['lo']}$ & ${r['hi']}$ & ${r['lo_val']:.4f}$--${r['hi_val']:.4f}$ & ${r['width']:.4f}$ & "
              f"${r['return_time']}$ & ${r['word']}$ \\\\  [cuts {r['lo_cut']}, {r['hi_cut']}]")


if __name__ == '__main__':
    main()
