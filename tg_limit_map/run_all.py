"""Run every script of this directory in order, and check each one's verdict line and recorded output against what the CURRENT
papers print; exit nonzero if anything fails. The three papers (one directory: they share the census and the engines):

  I    The limit map of perpendicular beams in right triangles I: the integer atlas and the finite points
  II   The limit map of perpendicular beams in right triangles II: rooms and the Aaronson--Keane walk
  III  The limit map of perpendicular beams in right triangles III: one continued-fraction rule for the staying finite points
       on the bottom strip of every scale

  python run_all.py            every figure and every measurement of the three papers (about fifteen minutes on two cores)
  python run_all.py --full     also the whole tower census of the research run behind III, Section 5 (selfsim_towers.py 200
                               2000: every G in (1/4, 1/2) with q <= 200 and the towers over every finite seed with q <= 60;
                               about fifteen minutes more)

The papers' proofs use no computation. The scripts are the research keepers, copied (see README.md and MANIFEST.md), and two thin
drivers; each writes its record to data/ and its figure to figs/ (file names as in the papers' sources). Every check line names
the paper and the statement it reproduces, with the statement numbers of the current versions.
"""
import ast
import json
import os
import re
import subprocess
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, 'data')


def load(name):
    with open(os.path.join(D, name)) as f:
        return json.load(f)


def line(out, prefix):
    return next(l for l in out.split('\n') if l.startswith(prefix))


# ===================================================================================================================== I
def chk_atlas(out):
    d = load('finite_atlas_Q128.json')
    S, R = d['summary'], d['rows']
    G = [Fr(r['G']) for r in R]
    mid = [r for r in R if Fr(1, 4) < Fr(r['G']) < Fr(1, 2)]
    q4 = [r for r in R if Fr(r['G']) == Fr(1, 4)]
    low = [r for r in R if Fr(r['G']) < Fr(1, 4)]
    high = [r for r in R if Fr(r['G']) >= Fr(1, 2)]
    nir = sum(1 for r in mid + q4 if not r['inrange'])
    mx = max(r['maxlev'] for r in R)
    return [(f'I, Section 6: rationals with even q <= 128 split exactly, cap max(200, 12q): {S["finite"]} finite points of T_G '
             '(paper: 154)', S['finite'] == 154),
            (f'I, Section 6: {len(mid) + len(q4)} in [1/4, 1/2) ({len(mid)} in the open interval, {len(q4)} at 1/4), of which {nir} '
             f'not in range; {len(low)} below 1/4; {len(high)} at or above 1/2 (paper: 87 in [1/4, 1/2), 29 not in range, 67 below '
             '1/4, none above 1/2)', len(mid) + len(q4) == 87 and nir == 29 and len(low) == 67 and len(high) == 0),
            (f'I, Section 6: highest level reached by a cell {mx} (paper: 7)', mx == 7),
            (f'I, Section 6 / Theorem 1: all have 4 | q (q mod 4 = {S["q_mod4"]}); every partition tiles (0, 1) exactly '
             f'({S["tiles_all"]}); the leg opens on both sides of every point (failures {len(S["P1_fail"])}), no overlap',
             set(S['q_mod4']) == {'0'} and S['tiles_all'] and not S['P1_fail'] and not S['overlap'] and len(G) == 154)]


def chk_nonfinite(out):
    d = load('census_nonfinite.json')
    S, R = d['summary'], d['rows']
    cert = [r for r in R if r['verdict'] == 'certified_nonfinite']
    # every certificate's return step, per G (the record keeps only the first): recomputed with the script's own follow()
    sys.path.insert(0, HERE)
    argv, sys.argv = sys.argv, sys.argv[:1]                    # census_nonfinite reads its cap from sys.argv at import
    try:
        from census_nonfinite import follow
    finally:
        sys.argv = argv
    second, counts, parity = [], [], True
    for r in cert:
        G = Fr(r['G'])
        ks = sorted(x[1][2] for x in (follow(i, G.numerator, G.denominator, S['cap']) for i in range(G.denominator // 2))
                    if x[0] == 'never')
        counts.append(len(ks))
        parity &= len(ks) % 2 == 0
        second.append(ks[1] if len(ks) > 1 else None)
    ok2 = all(k is not None and k <= 1768 for k in second)
    return [(f'I, Section 6 (Lemma 6.1): of the {S["candidates"]} rationals with 4 | q <= 128 below 1/2, {S["finite"]} tile (the '
             f'census\'s 154, each closing with the census\'s hits) and {S["certified_nonfinite"]} are certified non-finite by a '
             f'position-shift return, {S["undecided"]} undecided; latest first certificate at step {S["max_return_step"]} '
             '(paper: 435, 281 none finite, within 1768 steps)',
             S['candidates'] == 435 and S['finite'] == 154 and S['certified_nonfinite'] == 281 and S['undecided'] == 0
             and S['max_return_step'] == 1768 and S['new_finite'] == [] and S['cert_kinds'] == ['position']),
            (f'I, Section 6: certified lattice intervals per point {min(counts)} to {max(counts)}, all even: {parity}; the second '
             f'certificate of every point within {max(second)} steps (paper: "within 1768 steps to at least two intervals of each '
             'of them (an even number)")', len(cert) == 281 and min(counts) >= 2 and parity and ok2)]


def chk_gap(out):
    d = load('gap_alternation.json')
    S, R = d['summary'], d['rows']
    Ks = Counter(int(Fr(r['K'])) for r in R)
    return [(f'I, Section 6 (Theorems 5.1, 5.4 at the {S["points"]} points; {S["cells"]} cells, {S["junctions"]} junctions): fails '
             f'{S["fails"]}; controls fire ({S["control_K_max_holds_at_defect"]} max-version, '
             f'{S["control_signed_slope_mismatches"]} signed-slope mismatches)',
             S['ALL_OK'] and S['points'] == 154 and all(v == 0 for v in S['fails'].values())),
            ('I, Section 6: the gaps alternate at all 154 and the total kink is an odd multiple of q/2 at all 154',
             S['fails']['C5'] == 0 and S['fails']['C6'] == 0 and all(k % 2 == 1 for k in Ks)),
            (f'I, Section 6: chi = 1 at {Ks[1]} points; chi takes the values {sorted(Ks)} (paper: 99; 1, 3, 5, 7, 9, 11, 13, 17, 19, 33)',
             Ks[1] == 99 and sorted(Ks) == [1, 3, 5, 7, 9, 11, 13, 17, 19, 33]),
            (f'I, Section 6: number of kinked cells {S["kinked_cells_hist"]} (paper: 1 at 134, 2 at 18, 3 at 2)',
             S['kinked_cells_hist'] == {'1': 134, '2': 18, '3': 2})]


def chk_eta(out):
    a, b = line(out, '(A)'), line(out, '(B)')
    ff = dict(ast.literal_eval(b.split('first failure at m*eta: ')[1]))
    nB = int(b.split(': ')[1].split(' finite points')[0])
    nA = int(a.split(': ')[1].split(' class points')[0])
    return [(f'I, Remark 5.3: eta = 1/(q A_*) exact at |G - G*| = eta at all {nB} points; first failure, doubling the distance, '
             f'at m eta: {ff} (paper: 154; 2 eta at 98, 4 eta at 44, 8 eta at 8, 16 eta at 4)',
             nB == 154 and 'failures 0' in b and ff == {2: 98, 4: 44, 8: 8, 16: 4}),
            (f'III, Corollary 3.7, the cell count K + (3 + a_1 + a_3 + ... + a_n)/2, against the exact cells at {nA} class points '
             '(K = -1..3, q <= 300): failures 0', nA > 0 and 'failures 0' in a)]


def chk_above(out):
    S = load('above_half.json')['summary']
    ev, od = S['even'], S['odd']
    return [(f'I, Section 6 and Corollary 4.10: above 1/2, even q: {ev["n"]} values of G (q <= {ev["qmax"]}); the launches of '
             f'(e - 1, 1) that never close have length q x {ev["never_over_q"]} / q at every one (paper: exactly 2/q, all 144 '
             'values with q <= 80)', ev['n'] == 144 and ev['qmax'] == 80 and ev['never_over_q'] == ['2'] and ev['open'] == 144),
            (f'controls: odd q, {od["n"]} values, all closed ({od["closed"]}); the model agrees with the exact leg walk '
             f'({ev["walk_mism"] + od["walk_mism"]} mismatches) and with split_fans ({ev["split_agree"] + od["split_agree"]}/'
             f'{ev["split_rows"] + od["split_rows"]})', od['closed'] == od['n'] and ev['walk_mism'] == 0 and od['walk_mism'] == 0
             and ev['split_agree'] == ev['split_rows'] and od['split_agree'] == od['split_rows'])]


CERT = {   # I, Remark 5.5, the table as printed: (type, step, A, C) of each line s = Ae + C tight at the lower / upper end
    2: ({('box', None, 0, 0)}, {('sign', 1, 2, 0)}),
    18: ({('sign', 1, 2, 0), ('rounding', 7, 22, -7)}, {('rounding', 9, 28, -9), ('sign', 16, 48, -16)}),
    22: ({('rounding', 9, 28, -9)}, {('rounding', 11, 34, -11)}),
    26: ({('rounding', 11, 34, -11), ('rounding', 25, 74, -25)}, {('box', None, 0, 1), ('rounding', 13, 40, -13)})}


def chk_cert(out):
    got, cells = {}, []
    for l in out.split('\n'):
        m = re.match(r'cell \((\S+), (\S+)\), l = (\d+): lower (\[.*\]); upper (\[.*\])$', l)
        if m:
            cells.append((m.group(1), m.group(2), int(m.group(3))))
            got[int(m.group(3))] = (set(ast.literal_eval(m.group(4))), set(ast.literal_eval(m.group(5))))
    kinks = [max(x[2] for x in got[k][0]) - min(x[2] for x in got[k][0]) for k in sorted(got)]
    return [(f'I, Remark 5.5 (and Section 1): G* = 7/40 has the cells {[(a, b) for a, b, _ in cells]} with closing hits '
             f'{[c[2] for c in cells]}; the step words as printed (cert_740.py asserts them) (paper: (0, 7/10), (7/10, 4/5), '
             '(4/5, 9/10), (9/10, 1); 2, 18, 22, 26)',
             cells == [('0', '7/10', 2), ('7/10', '4/5', 18), ('4/5', '9/10', 22), ('9/10', '1', 26)]),
            ('I, Remark 5.5: the constraints tight at the ends of the four cells are exactly the lines of the printed table '
             '(type, step, s = Ae + C)', got == CERT),
            (f'I, Remark 5.5: kinks {kinks}, sum {sum(kinks)} = (q/2) chi with chi = {Fr(sum(kinks), 20)} (paper: 20, 40, chi = 3)',
             kinks == [0, 20, 0, 40])]


def chk_fig_atlas(out):
    P = [l for l in out.split('\n') if l.startswith('panel ')]
    return [(f'I, Figure 1: the atlas near 7/40 drawn exactly, ell <= 26 on 1/4 <= e <= 1/2 and ell <= 40 on the box 17/50 <= e <= '
             '9/25, 3/5 <= s <= 1; tiling exact, every interior side on an integer line s = Ae + C with A >= 0, the four sections '
             'at e* = 7/20 the cells of Figure 2 (closing hits 2, 18, 22, 26), kinked cells ending at corners (fig_atlas.py asserts '
             f'each): {"; ".join(p.split(":")[0] for p in P)}',
             len(P) == 2 and 'ell <= 26' in P[0] and 'ell <= 40' in P[1] and all("'mismatches': 0" in p and "'area_ok': True" in p
                                                                                 for p in P))]


def chk_fig_fp(out):
    l = line(out, 'G* = 7/40')
    return [(f'I, Figure 2: {l} (paper: eta = 1/2960; slopes 2, 22 / 28, 48 and 34, 74 / 0, 40; kinks 20 and 40, '
             'chi = 3; gaps alternate +, -, +, -)',
             'eta = 1/2960' in l and 'chi = 3' in l and 'junction slopes [(0,), (2, 22), (28, 48), (34, 74), (0, 40)]' in l
             and 'gap sides [1, -1, 1, -1]' in l and "('9/10', '1', 26)" in l)]


def chk_fig_above(out):
    l = line(out, 'classes ')
    c = ast.literal_eval(l[len('classes '):])
    want = {4: (1, 8, 3, 8), 8: (3, 8, 5, 8), 12: (5, 8, 7, 8), None: (7, 8, 1, 1)}
    got = {k: tuple(int(x) for x in re.findall(r'-?\d+', v[1])) for k, v in c.items()}
    return [(f'I, Figure 3: G = 9/16, the launches of (1/8, 3/8), (3/8, 5/8), (5/8, 7/8) close at hits 4, 8, 12 and those of '
             f'(7/8, 1), of length 1/8 = 2/q, never close (the walk = the exact orbit at every launch k/1009): {got}',
             got == want)]


# ===================================================================================================================== II
def chk_fig_rooms(out):
    l = line(out, 'cells ')
    cells = ast.literal_eval(l.split('cells ')[1].split('; s_K')[0])
    sK = l.split('s_K = ')[1].split(';')[0]
    below = [c for c in cells if Fr(c[1]) <= Fr(sK)]
    above = [c for c in cells if Fr(c[0]) >= Fr(sK)]
    return [(f'II, Figure 1: G = 3/68, four cells {[(a, b) for a, b, _, _ in cells]}, s_K = {sK}; max levels below s_K '
             f'{[c[3] for c in below]}, above {[c[3] for c in above]} (paper: s_K = 9/17, below s_K fold below level 3, above climb '
             'to level 3; the cell (9/17, 10/17))',
             len(cells) == 4 and sK == '9/17' and all(c[3] < 3 for c in below) and all(c[3] == 3 for c in above)
             and ('9/17', '10/17') in [(a, b) for a, b, _, _ in cells])]


def chk_fig_room(out):
    l = line(out, "G'=")
    want = ["G'=2/13", 'theta=1/4', 'x0=1/78', 'v=11/12', 'cell=(Fraction(1, 2), Fraction(1, 1))', 'psi=7/12', "theta'=1/2"]
    return [(f'II, Figure 2: {l} (paper: G\' = 2/13, theta = 1/4, x_0 = 1/78, v = 11/12 in the cell [1/2, 1), Psi = 7/12, '
             "theta' = 1/2)", all(w in l for w in want))]


def chk_fig_pairs(out):
    l = line(out, 'G = 3/68')
    return [(f'II, Figure 3: {l[:170]} (paper: G = 3/68, j = 2, G_j = 15/68)',
             'j = 2' in l and 'G_j = 15/68' in l and 'drawn orbit OK' in l and 'control (wrong shift) fires' in l)]


def chk_fig_blocks(out):
    a, b = line(out, 'G = 3/68:'), line(out, 'G = 7/108:')
    kinds_a = [l.strip() for l in out.split('G = 7/108:')[0].split('\n') if l.startswith('    (')]
    w = line(out, 'drawn walk at G = 7/108')
    blocks = [int(x) for x in re.findall(r", (\d)\)", w.split('stages ')[1])]
    return [('II, Figure 4(a): G = 3/68: B = 27/68, theta_0 = 1/3, I_0 = (25/68, 27/68); all 1008 launches agree with T_G; '
             f'kinds {[k.split(":")[0] for k in kinds_a]} (every walk at most one excursion, in block 0) (paper: B = 9G, I_0 = '
             '(25/68, 27/68) the one cell of A(1/3), every walk one excursion and folds)',
             'B = 27/68' in a and "theta ['1/3'" in a and 'I_0 = (25/68, 27/68)' in a and 'all 1008 launches agree' in a
             and all(("('fold', (0,))" in k or "()" in k) for k in kinds_a)),
            (f'II, Figure 4(b): G = 7/108: B = 7/12 > 1/2, continuation zone (1 - B, B] = (45/108, 63/108]; all 1008 launches '
             f'agree with T_G; the walk of s = 897/1009 has excursions in blocks {blocks}, then folds (paper: blocks 1, 0, 1)',
             'B = 7/12' in b and 'all 1008 launches agree' in b and 's = 897/1009' in w and blocks == [1, 0, 1])]


def chk_climbs(out):
    rows = [ast.literal_eval(l) for l in out.split('\n') if l.startswith('(')]
    d = {r[0]: r for r in rows}
    a, b, c = d['1/33'], d['1020/22931'], d['3/68']
    return [(f'II, Section 4 (after Theorem 4.2): climbs to level K + 3 occur -- G = 1/33 (scale {a[1]}, {a[2]} strip): {a[3]} of '
             f'{a[4]} launches; G = 1020/22931 (scale {b[1]}, {b[2]} strip): {b[3]} of {b[4]}; none at 3/68 ({c[3]}) (paper: at '
             '1/33 on the middle strip of scale 2, at 1020/22931 on the bottom strip of scale 1)',
             a[1:3] == (2, 'middle') and a[3] > 0 and b[1:3] == (1, 'bottom') and b[3] > 0 and c[3] == 0)]


# ===================================================================================================================== III
def chk_coverage(out):
    cnt = {}
    for l in out.split('\n'):
        m = re.match(r'\s*(\d+)\s\s(.+)$', l)
        if m:
            cnt[m.group(2)] = int(m.group(1))
    cls = [cnt.get(f'class K={K}', 0) for K in (-1, 0, 1, 2)]
    up = [cnt.get(f'upper K={K}', 0) for K in (1, 2, 3, 5)]
    # the reconciliation with I, Section 6: which regions lie in [1/4, 1/2) and which below 1/4
    sys.path.insert(0, HERE)
    from census_coverage import region
    R = load('finite_atlas_Q128.json')['rows']
    hi = Counter(region(r) for r in R if Fr(r['G']) >= Fr(1, 4))
    lo = Counter(region(r) for r in R if Fr(r['G']) < Fr(1, 4))
    return [(f'III, Table 1: class points of (1.1) at K = -1, 0, 1, 2: {cls} = {sum(cls)}; corners {cnt.get("corner")}; the door '
             f'{cnt.get("door")}; upper strips K = 1, 2, 3, 5: {up} = {sum(up)}; not in range {cnt.get("bottom K=-1, not in range")}; '
             f'covered {sum(cls) + cnt.get("corner", 0)} of {sum(cnt.values())} (paper: 57 + 7 + 2 + 1 = 67; 7; 38; 10 + 1 + 1 + 1 = '
             '13; 29; 74 of 154)',
             cls == [57, 7, 2, 1] and cnt.get('corner') == 7 and cnt.get('door') == 38 and up == [10, 1, 1, 1]
             and cnt.get('bottom K=-1, not in range') == 29 and sum(cnt.values()) == 154),
            (f'III, Table 1 caption: no finite point on a bottom strip off the rule (1.1), and none in range off it at K = -1: '
             f'{[k for k in cnt if "off the rule" in k]}', not any('off the rule' in k for k in cnt)),
            (f'III, Table 1 against I, Section 6: in [1/4, 1/2) {dict(hi)} = {sum(hi.values())}; below 1/4 {dict(lo)} = '
             f'{sum(lo.values())} (I: 87 and 67)', sum(hi.values()) == 87 and sum(lo.values()) == 67),
            (f'I, Section 6: {line(out, "finite 154").split(";")[2].strip()} (paper: 281 of the 435 do not tile within the cap)',
             'candidates (4|q, G<1/2) 435, not tiled within the cap 281' in out)]


def chk_upper(K, want):
    def f(out):
        d = load(f'upper_census_K{K}_Q500.json')
        S = d['summary']
        return [(f'III, Section 5: upper strip of scale {K}, q <= 500: {S["finite_upper"]} finite points staying at the scale; '
                 f'{S.get("verdict_by_cap", 0)} G declared not finite at the cap (room normal form: open at all); census '
                 f'self-checks bad = {d["bad"]} (paper: {want})',
                 S['finite_upper'] == want and d['bad'] == [] and S.get('cap_nf_open', 0) == S.get('verdict_by_cap', 0))]
    return f


def chk_towers(out):
    d = load('towers_overstep.json')
    return [(f'III, Section 5, not in range, q <= 60, (1/4, 1/2): {", ".join(d["over_step_q60"])} (paper: 15/52, 19/56, 19/52, '
             '13/32, 19/44)', sorted(d['over_step_q60'], key=Fr) == sorted(['15/52', '19/56', '19/52', '13/32', '19/44'], key=Fr)),
            (f'III, Section 5 and Problem 2: their predicted towers: {d["n"]} points, {d["has_predicted"]} with the predicted '
             f'cells; {d["n"] - d["finite"]} open at the cap, the mismatch cap-independent at {d["mismatch_decided"]} of '
             f'{d["n"]}; {d["parent_open"]} with a parent open at the seed cap (paper: 140, none, 106)',
             d['n'] == 140 and d['has_predicted'] == 0 and d['mismatch_decided'] == 106)]


ONEROOM = {   # III, Section 5: theta_0 -> the scales K <= 5 at which xi = c_K + theta_0 is a finite point
    (4, 3): {0, 1, 2, 3}, (2, 1, 1, 2): {0, 1, 2, 3, 4}, (1, 2, 1, 3): {0, 1, 2}, (2, 7): {0, 1, 3}, (2, 5): {1, 4}, (2, 3): {2}}


def chk_oneroom(out):
    got, undec, g43 = {}, 0, None
    for l in out.split('\n'):
        if l.startswith('['):
            th, row = l.split('] ', 1)
            th = tuple(ast.literal_eval(th + ']'))
            row = ast.literal_eval(row)
            got[th] = {r[0] for r in row if r[-1] == 'F'}
            undec += sum(1 for r in row if r[-1] not in ('F', 'N'))
            if th == (4, 3):
                g43 = [r[1] for r in row if r[-1] == 'F']
    return [(f'III, Section 5 (and Problem 1): one room up, xi = c_K + theta_0, K = 0..5: finite at {got}; at every other scale an '
             f'interval of launches certified never to close (I, Lemma 6.1); undecided {undec}; [0; 4, 3]: G = {g43} (paper: '
             '[0; 4, 3] at K = 0..3, G = 13/136, 13/292, 13/500, 13/760; [0; 2, 1, 1, 2] at K <= 4; [0; 1, 2, 1, 3] at K <= 2; '
             '[0; 2, 7] at K = 0, 1, 3; [0; 2, 5] at K = 1, 4; [0; 2, 3] at K = 2 only)',
             got == ONEROOM and undec == 0 and g43 == ['13/136', '13/292', '13/500', '13/760'])]


def chk_classcells(out):
    d = load('classcells_list_all.json')
    n, T, rows = d['n'], d['tally'], d['rows']
    bad_count, bad_bound, bad_order, worst = [], [], [], None
    for r in rows:
        K, q, a = r['K'], r['q'], r['a']
        c = (K + 2) * (K + 3) - 1
        if r['ncells'] != K + (3 + sum(a[0::2])) // 2:
            bad_count.append(r['G'])
        pp = [1, c]                                   # numerators of the convergents of xi* = [c; a_1, ..., a_n]
        for x in a:
            pp.append(x * pp[-1] + pp[-2])
        P = lambda m: pp[m + 1]
        hits = []                                     # Corollary 3.7(ii), from the top of the leg down (block i, cell j)
        for i in range(1, len(a) + 1, 2):
            k = (a[0] - 1) // 2 if i == 1 else a[i - 1] // 2
            for j in range(1, k + 1):
                m = 2 * j if i == 1 else 2 * j - 1
                hits.append(2 * (m * P(i - 1) + P(i - 2)) - 2 * (K + 1) * (K + 2))
        allh = hits + r['rung_ell'] + r['top_ell']
        lim = q - 2 * (K + 1) * (K + 2)
        if hits != sorted(hits) or len(set(hits)) != len(hits) or hits[-1] != r['glue_ell']:
            bad_order.append(r['G'])
        if max(allh) >= lim:
            bad_bound.append(r['G'])
        slack = lim - max(allh)
        worst = slack if worst is None else min(worst, slack)
    return [(f'III, Corollary 3.7 (check): at every class point with q <= 600 ({n} points, K up to {max(r["K"] for r in rows)}, '
             f'digits up to {max(max(r["a"]) for r in rows)}) the cells of the exact leg are those listed -- positions {T["okA"]}, '
             f'closing times {T["okB"]}, the convergent form {T["okD"]}; rungs close at 2j + 2, the top cell at 2K + 4; controls '
             f'fire (unreversed chart passes {T["ctlA"]}, no shift passes {T["ctlB"]})',
             n == T['okA'] == T['okB'] == T['okC'] == T['okD'] and T['ctlA'] < n / 2 and 'ALL_OK' in out
             and 'rungs ell = 2j+2: True;  top cell ell = 2K+4: True' in out),
            (f'III, Corollary 3.7: the number of cells K + (3 + a_1 + a_3 + ... + a_n)/2 at all {n}: failures {len(bad_count)}; the '
             f'closing times increase strictly from the top of the leg down to the gluing cell: failures {len(bad_order)}',
             not bad_count and not bad_order),
            (f'III, the remark after Corollary 3.7: every closing hit is less than q - 2(K+1)(K+2) at all {n} (failures '
             f'{len(bad_bound)}; least slack {worst})', not bad_bound)]


def chk_window(out):
    a, b = line(out, r'$\theta_0 = \frac{5}{17}'), line(out, r'$\theta_0 = \frac{7}{23}')
    G = [1 / (2 * (1 + t)) for t in (Fr(5, 17), Fr(7, 23))]
    return [(f'III, Figure 2: theta_0 = 5/17 = [0; 3, 2, 2]: the edge ends a rung at the third level (a point of (1.1)); 7/23 = '
             f'[0; 3, 3, 2]: two rungs at the second level, the edge cuts one (the chain\'s verdicts = the cell test on T_G itself, '
             f'asserted); G = {G[0]}, {G[1]} (paper: 17/44 a finite point whose cells stay, 23/60 not)',
             a.count("'ok'") == 1 and a.rstrip(']').endswith("'ok')") and "2, 'cut')" in b and G == [Fr(17, 44), Fr(23, 60)])]


def chk_uaxis(out):
    a, b, c = line(out, 'bottom:'), line(out, 'middle:'), line(out, 'upper:')
    return [('III, Figure 3: theta_0 = 5/17 at G = 17/384 (bottom strip: 5 cells, I_0 = W(theta_0)), 17/316 (middle: the atom '
             'never closes, never climbs), 17/248 (upper: block 0 in the continuation zone, B > 1/2), asserted against T_G',
             'G = 17/384' in a and '5 cells' in a and 'G = 17/316' in b and 'stays at levels <= 3' in b and 'G = 17/248' in c
             and 'continuation zone' in c)]


def chk_classpoint(out):
    l = line(out, 'G* = 5/52')
    return [(f'III, Figure 4: {l} (paper: 4 cells; C_g = (5/13, 6/13) the only kinked cell, slopes 2, 28 at s_K and 18, 44 '
             'above, kink q/2 = 26; t_24; eta = 1/2392)',
             "('5/13', '6/13', 38)" in l and 'kinks [Fraction(0, 1), Fraction(26, 1), Fraction(0, 1), Fraction(0, 1)]' in l
             and 'lower slopes [Fraction(2, 1), Fraction(28, 1)]' in l and 'upper slopes [Fraction(18, 1), Fraction(44, 1)]' in l
             and 'nu_0 = 24' in l and 'eta = 1/2392' in l and len(ast.literal_eval(l.split('cells ')[1].split('; kinks')[0])) == 4)]


def chk_selfsim(out):
    l = line(out, 'fig4: cells G')
    g = [int(x) for x in re.findall(r', (\d+)\)', l.split(' G2 ')[0])]
    g2 = [int(x) for x in re.findall(r', (\d+)\)', l.split(' G2 ')[1])]
    return [(f'III, Figure 5: G = 45/116: {len(g)} cells, closing hits {g}; G\'\' = 5/12: {g2} (paper: 5 cells; rungs at 2, 6; the '
             'copy\'s cells close at 98, 62, 26, images of 10, 6, 2)', g == [98, 62, 26, 6, 2] and g2 == [10, 6, 2])]


def chk_zoom(out):
    P = re.findall(r'(c\d) level (\d): exact spot check (\d+)/(\d+); not closed within the cap (\d+) of (\d+) pixels', out)
    fr = [int(x[4]) / int(x[5]) for x in P]
    spot = all(int(x[2]) >= 0.95 * int(x[3]) for x in P)
    return [(f'III, Figure 6: {len(P)} panels from the stored floating-point zooms (cap 2e5 hits); not closed within the cap at '
             f'most {100 * max(fr):.3f}% of the pixels of a panel ({max(int(x[4]) for x in P)} of {P[0][5]}); exact spot checks '
             f'{[x[2] + "/" + x[3] for x in P]} (paper: "at most 0.9%", compared at its one decimal)',
             len(P) == 6 and round(100 * max(fr), 1) <= 0.9 and spot)]


def chk_block(out):
    l = line(out, 'vartheta = 13/29')
    return [('III, Figure 7: vartheta = 13/29 = [0; 2, 4, 2, 1]: c_1 = 2, c_2 = 4, vartheta\'\' = 1/3 (the point of Figure 5); '
             'the terminal cases rho = 0, 1, 2, 3 checked against T_G (closing hits, climbing intervals)',
             "c_1, c_2, vartheta'' = 2, 4, 1/3" in l and all(f'rho = {r}' in out for r in (0, 1, 2, 3)))]


def chk_corners(out):
    return [('III, Proposition 3.3 (check of the hand proof): the corners G*_J, J = 1..10, fall freely (0 bad); random G (0 bad); '
             'the controls off the corners fire 20/20', '(A) corners J=1..10: bad = 0' in out and 'bad = 0' in line(out, '(B)')
             and 'fails at 20/20' in out)]


def chk_scales(out):
    return [(f'III, Figure 1: {line(out, "ticks:")}; {line(out, "overlay per row")}; asserted: the overlay counts = Table 1 (29, 38, 10 + 1 + 1 [+1 at '
             'K = 5]) and Section 5 (11, 5, 2), no census point on a grey or hatched region, the ticks satisfy (1.1) (paper: ticks at the denominators of xi - c_K up to 70)',
             "one-room-up qmax {0: 300, 1: 400, 2: 500}" in out and 'DEN 70' in out)]


def steps(full):
    S = [('##### I: the integer atlas and the finite points',),
         ('finite_atlas.py', ['128'], '"tiles_all": true', chk_atlas),
         ('census_nonfinite.py', [], 'ALL_OK', chk_nonfinite),
         ('gap_alternation.py', [], '"ALL_OK": true', chk_gap),
         ('count_eta.py', [], 'ALL_OK', chk_eta),
         ('above_half.py', [], '"never_over_q"', chk_above),
         ('cert_740.py', [], 'ALL_OK', chk_cert),
         ('fig_atlas.py', [], 'wrote figs/fig_atlas', chk_fig_atlas),
         ('fig_fp.py', [], 'wrote figs/fig_fp', chk_fig_fp),
         ('fig_above.py', [], 'wrote figs/fig_above', chk_fig_above),
         ('##### II: rooms and the Aaronson--Keane walk',),
         ('fig_rooms.py', [], 'wrote figs/fig_rooms', chk_fig_rooms),
         ('fig_room.py', [], 'ALL_OK', chk_fig_room),
         ('fig_pairs.py', [], 'wrote figs/fig_pairs', chk_fig_pairs),
         ('fig_blocks.py', [], 'wrote figs/fig_blocks', chk_fig_blocks),
         ('climbs.py', [], "'1/33'", chk_climbs),
         ('##### III: one continued-fraction rule for the staying finite points on the bottom strip of every scale',),
         ('census_coverage.py', [], 'not tiled within the cap', chk_coverage),
         ('strip_census.py', ['0:300', '1:400', '2:500'], 'K=2 q<=500', None),
         ('recurring_tails.py', [], 'ALL OK', None),
         ('oneroom.py', ['200000'], '[2, 3]', chk_oneroom),
         ('towers_overstep.py', [], 'ALL OK', chk_towers)]
    for K, want in ((1, 21), (2, 12), (3, 8)):
        S.append(('upper_census.py', [str(K), '500'], None, chk_upper(K, want)))
    S += [('classcells_list.py', ['600', '--all'], 'ALL_OK', chk_classcells),
          ('corner_freefall.py', [], 'ALL_OK', chk_corners),
          ('fig_scales_census.py', [], 'ALL_OK', chk_scales),
          ('fig_window.py', [], 'ALL_OK', chk_window),
          ('fig_uaxis.py', [], 'ALL_OK', chk_uaxis),
          ('fig_classpoint.py', [], 'ALL_OK', chk_classpoint),
          ('fig_selfsim.py', [], 'wrote figs/fig4.pdf', chk_selfsim),
          ('fig_zoom.py', [], 'ALL_OK', chk_zoom),
          ('fig_block.py', [], 'ALL_OK', chk_block)]
    if full:
        S.append(('selfsim_towers.py', ['200', '2000'], '"T2_n"', None))
    return S


def main():
    full = '--full' in sys.argv
    only = [a for a in sys.argv[1:] if a.endswith('.py')]            # optional: run only the named steps (their data must exist)
    if not only and os.path.exists(os.path.join(D, 'strip_census.json')):
        os.remove(os.path.join(D, 'strip_census.json'))       # strip_census.py appends to an existing record
    bad, T0 = [], time.time()
    for st in steps(full):
        if len(st) == 1:
            print(st[0], flush=True)
            continue
        script, args, verdict, post = st
        if only and script not in only:
            continue
        name = ' '.join([script] + args)
        print(f'=== {name}', flush=True)
        t0 = time.time()
        p = subprocess.run([sys.executable, os.path.join(HERE, script)] + args, cwd=HERE, capture_output=True, text=True)
        tail = (p.stdout.strip().split('\n') or [''])[-1]
        ok = p.returncode == 0 and (verdict is None or verdict in p.stdout)
        print(f'  [{"ok" if ok else "FAIL"}] exit {p.returncode}; last line: {tail[:160]}  ({time.time() - t0:.0f} s)', flush=True)
        if not ok:
            print(p.stderr[-2000:])
            bad.append(name)
            continue
        if script == 'recurring_tails.py':
            for l in p.stdout.split('\n'):
                if l.startswith('  ['):
                    print('  ' + l.strip().replace('] ', '] III, Section 5: ', 1), flush=True)
        try:
            res = post(p.stdout) if post else []
        except Exception as ex:                                 # a check that cannot parse its input fails, it does not crash
            res = [(f'{name}: check raised {type(ex).__name__}: {ex}', False)]
        for label, c in res:
            print(f'  [{"ok" if c else "FAIL"}] {label}', flush=True)
            if not c:
                bad.append(label)
    print(f'total {time.time() - T0:.0f} s')
    print('ALL OK' if not bad else f'FAILED: {bad}')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
