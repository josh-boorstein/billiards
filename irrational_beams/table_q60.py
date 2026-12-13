"""[Deposit] Table 2 (tab_q60.tex): the 42 finite points of T_G with denominator <= 60 -- ell_max, status, e_2, and the result that proves
non-degeneracy -- built from the records of limit_census.py, e2_census.py, overstep_lift.py and lift_check.py. Paper:
"Non-degenerate finite points of a limit map lift to irrational right triangles with finitely many perpendicular beams" (in
preparation). Research name: probes/s1105_table_q60.py, copied verbatim except imports, paths (records read from data/, the table
written to data/tab_q60.tex; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1105 — beamcorr referee A R17 (a): the finite points of T_G with q <= 60 as a table (was a paragraph of prose in §near).

A table built from stored exact data, not a new measurement.  Rows: the 37 in-range points (data/s979_limit_census_Q60.json: per-cell
hits, the strict check) and the five over-step points (data/s1104_overstep_lift.json).  Columns: G*, the largest number of hits of a
cell (ell_max; was H, renamed s1112 referee B B7), the status, e2 (decimal, 4 significant figures; exact values in the data files).  Status codes, as in the paper's §near:
  L   non-degenerate, every inequality strict; lifts by Theorem L (e2 from data/s1103_e2_census.json; 29/60 from eq:N2ST, j = 15)
  L5  non-degenerate through (H5) (3/16, 1/16; e2 from data/s979_lift.json second_order, shapes N3, Z)
  L+  over-step (steps m + 1), non-degenerate; lifts (s1104)
  F   degenerate; own shape finite in every panel tested (7/32, 3/40; [NCYL-752])
  G   degenerate; a gap of long beams next to the junction in every panel tested (5/28, 7/40, 9/40, 9/52, 11/52; [NCYL-752], [NCYL-779])
  D+  over-step, degenerate ((H5) fails: 13/32)
CONTROLS (asserted): 37 + 5 rows; 28 L, 2 L5, 4 L+, 2 F, 5 G, 1 D+ (the counts the prose stated); every L/L5/L+ row has e2 != 0; the
census's degenerate rows are exactly the F, G and L5 rows; every G* has 4 | q and G* < 1/2.
s1112 (referee B B11): a column `by` — the result of the paper that proves non-degeneracy and e2 != 0 at a lifting row:
  4.10 corner 1/(2J(J+1)) (cor:cornerslift) · 5.3 (ST) point 1/2 - 1/(4j), j >= 2 (cor:STlift) · 5.2 other point of the class
  eq:rule (thm:striplift; CF rule tested here) · blank: exact computation only (s1112 B10 (b): App A's three points, 1/16,
  3/16, 5/24, included — no computation is a proof tier).
  CONTROLS (asserted): 5 / 14 / 7 / 8 lifting rows; the stored e2 equals Cor 4.10's (2J+1)^2/(12J^2(J+1)^2) at every corner and
  eq:N2ST's (4j^2-1)(2j^2+1)/(48j^3) at every (ST) point (so the column could fail on the data).
Not pre-registered: a table.  PRIOR ART: beamcorr §near prose (s1056 R16 (a), s1103 B13 (a), s1104 R3 (a)).  DATA: the three files above.
Output: tex/beamcorr/tab_q60.tex (pasted into beamcorr.tex; re-run and diff to check).
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1105_table_q60.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
from fractions import Fraction as Fr
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FINITE = {'7/32', '3/40'}
GAP = {'5/28', '7/40', '9/40', '9/52', '11/52'}
H5 = {'3/16': 'N3', '1/16': 'Z'}


def dec(x):
    if x is None:
        return '---'
    v = float(Fr(x))
    s = f'{v:.4g}'
    if 'e' in s:
        a, b = s.split('e')
        s = f'{a}\\cdot 10^{{{int(b)}}}'
    return f'${s}$'


def frac(g):
    g = Fr(g)
    return f'$\\frac{{{g.numerator}}}{{{g.denominator}}}$'


def cf(x):
    out = []
    while True:
        a = x.numerator // x.denominator
        out.append(a)
        x -= a
        if x == 0:
            return out
        x = 1 / x


def by(g, e2):
    for J in range(1, 40):
        if g == Fr(1, 2 * J * (J + 1)):
            assert Fr(e2) == Fr((2 * J + 1) ** 2, 12 * J * J * (J + 1) ** 2), (g, e2)
            return '4.10'
    for j in range(2, 80):
        if g == Fr(1, 2) - Fr(1, 4 * j):
            assert Fr(e2) == Fr((4 * j * j - 1) * (2 * j * j + 1), 48 * j ** 3), (g, e2)
            return '5.3'
    xi = 1 / (2 * g)
    for K in range(-1, 20):
        c = (K + 2) * (K + 3) - 1
        if c < xi < c + 1:
            a = cf(xi)[1:]
            if len(a) % 2 == 1 and a[0] % 2 == 1 and all(x % 2 == 0 for x in a[1:]) and a[-1] >= 2:
                return '5.2'
    return ''                                   # s1112 B10 (b): App A is no longer a proof tier


def main():
    census = json.load(open('data/limit_census_Q60.json'))
    e2c = {r['G']: r.get('e2') for r in json.load(open('data/e2_census.json'))['rows']}
    so = {r['name']: r['e2'] for r in json.load(open('data/lift_check.json'))['second_order']}
    over = json.load(open('data/overstep_lift.json'))['points']
    rows = []
    for r in census:
        g = r['G']
        if g in H5:
            st, e2 = 'L5', so[H5[g]]
        elif g in FINITE:
            st, e2 = 'F', None
        elif g in GAP:
            st, e2 = 'G', None
        else:
            assert r['lift_ok'] and not r['degenerate'], g
            st, e2 = 'L', e2c[g]
            if e2 is None:                      # 29/60 = (ST) j = 15, a class point: eq:N2ST (s1103 census could not run second_order)
                j = 15
                assert Fr(g) == Fr(1, 2) - Fr(1, 4 * j), g
                e2 = str(Fr((4 * j * j - 1) * (2 * j * j + 1), 48 * j ** 3))
        assert (st in ('F', 'G', 'L5')) == bool(r['degenerate']), g
        rows.append((Fr(g), max(r['hits']), st, e2))
    for o in over:
        st = 'L+' if o['check']['ok'] else 'D+'
        rows.append((Fr(o['G']), max(o['hits']), st, o.get('e2')))
    rows.sort()
    cnt = {}
    for _, _, st, _ in rows:
        cnt[st] = cnt.get(st, 0) + 1
    assert len(rows) == 42 and cnt == {'L': 28, 'L5': 2, 'L+': 4, 'F': 2, 'G': 5, 'D+': 1}, cnt
    assert all(Fr(e2) != 0 for _, _, st, e2 in rows if st in ('L', 'L5', 'L+'))
    assert all(g.denominator % 4 == 0 and g < Fr(1, 2) for g, _, _, _ in rows)
    rows = [(g, h, st, e2, by(g, e2) if st in ('L', 'L5', 'L+') else '') for g, h, st, e2 in rows]
    nby = {}
    for r in rows:
        if r[2] in ('L', 'L5', 'L+'):
            nby[r[4]] = nby.get(r[4], 0) + 1
    assert nby == {'4.10': 5, '5.3': 14, '5.2': 7, '': 8}, nby
    half = (len(rows) + 1) // 2
    cols = [rows[:half], rows[half:]]
    lines = ['\\begin{tabular}{lllll@{\\qquad}lllll}',
             '$G^*$ & $\\ell_{\\max}$ & & $e_2$ & by & $G^*$ & $\\ell_{\\max}$ & & $e_2$ & by \\\\ \\hline']
    for i in range(half):
        cells = []
        for c in cols:
            if i < len(c):
                g, h, st, e2, b = c[i]
                cells += [frac(g), str(h), st.replace('+', '$^+$'), dec(e2), b]
            else:
                cells += ['', '', '', '', '']
        lines.append(' & '.join(cells) + ' \\\\')
    lines.append('\\end{tabular}')
    out = Path('data/tab_q60.tex')
    out.write_text('\n'.join(lines) + '\n')
    print(cnt, nby, out)


if __name__ == '__main__':
    main()
