"""[Deposit] Helper: generated(K, qmax), the points of the class (1.1) of III at scale K (digits a_1 <= 15, a_i <= 12, n <= 5), imported by
count_eta.py and classcells_list.py. Paper III: "The limit map of perpendicular beams in right triangles III: one
continued-fraction rule for the staying finite points on the bottom strip of every scale". Research name:
probes/s1052_class_k1.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under tg_limit_map/) and this
paragraph. Only generated is used here; its main block (the research check of Corollary 3.6 of III) reads a research record not in
the deposit (data/s1005_strip_lift.json) and is not run.

s1052 — S5 of the T_G I theorem economy: at a class point the leg has ONE kinked cell, the gluing cell, kink q/2 ([CLASS-K1]).

OBJECT. The [W-CF-K] class: finite points of T_G on the bottom strip of scale K >= -1, 1/(2G) = [c; a1, ..., an],
c = (K+2)(K+3) - 1, n odd, a1 odd, a2..an even (F `thm:WCFK`). Cells, tight lines and kinks exactly as in
probes/s1049_gap_alternation.py (kink of a cell = max - min slope of its tight lines at an end; [TG-ALT]), via
probes/s1021_finite_atlas.py. s_K := (K+1)(K+2) e*, e* = 2G (F `thm:striplift`; s_{-1} = 0).
CLAIM (restating Theorem 2's "non-degenerate" in T_G-native terms, user s1052 S5 (A)). At every class point:
 (C1) exactly one cell is kinked; (C2) it is the cell with lower end s_K (the gluing cell of `thm:striplift`);
 (C3) its kink is q/2, so K_kink := Σκ/(q/2) = 1 in [TG-KODD]'s notation;
 (C4) PROOF STEP (the one not read off thm:striplift yet): at each end of the gluing cell exactly TWO tight lines (the
      designated pair), so the kink equals |γ'| of (H4) — no third tight line widens the spread.
PRE-REGISTERED (s1052, after the 307/307 scratch run data/scratch/s1052/class_kink.py on s1005's set, K = 0..5, which
checked (C1) ⊕ (C3) only; before this run): (C1)-(C4) on (a) s1005's 307 points and (b) class points GENERATED here from the
CF rule at K = -1 .. 3 (K = -1 absent from (a)), q <= QMAX.
Could come out otherwise: a second kinked cell (H2 fails off the gluing cell), a kink 3q/2, 5q/2 (K_kink = 3, 5 occur at other
finite points, s1049 census), the kinked cell not at s_K, or a third tight line at the gluing end. CONTROL: the same test
(C1 ∧ C3) on the s1049 finite points (q <= 128) that are NOT class points must FAIL at some of them — else it does not
discriminate.
PRIOR ART: rulings.py --grep "kinked cell" -> none; grep 'one kinked' / 'only kinked' / 'single kink' in general_triangles.md
 -> none; §s1049 (5) census (K = 1 at 99 of 154 points, not tied to the class); §s1005 [STRIP-LIFT] (H2/H4 at class points,
 γ' = q/2 — the input this restates).
DATA: data_index.py --grep kink -> data/s1049_gap_alternation.json (q <= 128, 154 points; 10 class points, all K = 1, one
 kinked cell); data/s1005_strip_lift.json (307 class points, no kink field).
RUN 2 (s1052, after audits/s1052_audit_class_k1.md): run 1 admitted xi = [c; 1] (5 non-class points, G = 1/4, 1/12, ...)
 and let C4 pass vacuously on an empty end list; both fixed. The K = -1 end s = 0 (box = p_0 line ⊕ t_h) is not C4's object.
Usage: python probes/s1052_class_k1.py [QMAX=600] -> data/s1052_class_k1.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import json
import sys
from fractions import Fraction as Fr
from collections import Counter
from itertools import product

from finite_atlas import cells_at, tight_lines


def cf_value(c, digits):
    x = Fr(digits[-1])
    for a in reversed(digits[:-1]):
        x = a + 1 / x
    return c + 1 / x


def generated(K, qmax):
    c = (K + 2) * (K + 3) - 1
    out = set()
    for n in (1, 3, 5):
        odd = range(1, 16, 2)
        even = range(2, 13, 2)
        for a1 in odd:
            if n == 1 and a1 == 1:
                continue                     # last digit must be >= 2 (thm:WCFK); [c; 1] = c + 1 is the strip's edge (audit S)
            for rest in product(even, repeat=n - 1):
                xi = cf_value(c, (a1,) + rest)
                G = 1 / (2 * xi)
                if G.denominator <= qmax:
                    out.add(G)
    return out


def check(G, K):
    q = G.denominator
    cells, st = cells_at(G, cap=max(200, 12 * q))
    if st != 'finite':
        return dict(G=str(G), K=K, status=st)
    e = 2 * G
    sK = (K + 1) * (K + 2) * e
    kinks, ntl = [], []
    for c in cells:
        Tl = tight_lines(c, e, c['lo'], False)
        Th = tight_lines(c, e, c['hi'], True)
        kinks.append(max(L[0] for L in Tl) - min(L[0] for L in Tl))
        ntl.append((len(Tl), len(Th)))
    kinked = [i for i, k in enumerate(kinks) if k > 0]
    g = [i for i, c in enumerate(cells) if c['lo'] == sK]
    r = dict(G=str(G), K=K, q=q, status='finite', nkinked=len(kinked), Kkink=str(sum(kinks) / Fr(q, 2)))
    r['C1'] = len(kinked) == 1
    r['C2'] = r['C1'] and len(g) == 1 and kinked[0] == g[0]
    r['C3'] = r['C1'] and kinks[kinked[0]] == Fr(q, 2)
    # at K = -1 the gluing cell is the bottom cell: its lower end s = 0 is the box, the designated pair sits at its top
    # and (by the reversal) at s = 0's image; count tight lines at the gluing cell's interior end(s)
    if r['C2']:
        lo_n, hi_n = ntl[g[0]]
        ends = ([lo_n] if cells[g[0]]['lo'] > 0 else []) + ([hi_n] if cells[g[0]]['hi'] < 1 else [])
        r['tight_at_glue_ends'] = ends
        r['C4'] = bool(ends) and all(x == 2 for x in ends)   # audit S: all([]) was vacuously True
    else:
        r['C4'] = False
    return r


def main(qmax):
    S = json.load(open('data/s1005_strip_lift.json'))
    pts = {}
    for row in S['rows']:
        if row['cf'][-1] >= 2:               # s1005's set is the class proper; guard anyway
            pts[Fr(row['G'])] = row['K']
    src_a = set(pts)
    for K in range(-1, 4):
        for G in generated(K, qmax):
            pts.setdefault(G, K)
    rows = [check(G, K) for G, K in sorted(pts.items(), key=lambda t: (t[1], t[0].denominator))]
    fin = [r for r in rows if r['status'] == 'finite']
    tally = {c: sum(r[c] for r in fin) for c in ('C1', 'C2', 'C3', 'C4')}
    perK = Counter(r['K'] for r in fin)
    # control: non-class finite points of the s1049 set
    D = json.load(open('data/s1049_gap_alternation.json'))['rows']
    ctrl = [x for x in D if Fr(x['G']) not in pts]
    ctrl_fail = sum(1 for x in ctrl if not (x['nkinked'] == 1 and x['K'] == '1'))
    summary = dict(qmax=qmax, n=len(rows), finite=len(fin), not_finite=len(rows) - len(fin), from_s1005=len(src_a),
                   perK=dict(sorted(perK.items())), tally=tally,
                   control_nonclass=len(ctrl), control_fail=ctrl_fail,
                   bad=[r for r in fin if not (r['C1'] and r['C2'] and r['C3'] and r['C4'])][:10])
    ok = (len(fin) == len(rows) and all(v == len(fin) for v in tally.values()) and ctrl_fail > 0)
    summary['ALL_OK'] = ok
    json.dump(dict(summary=summary, rows=rows), open('data/s1052_class_k1.json', 'w'), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != 'bad'}), 'bad:', summary['bad'][:3])


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 600)
