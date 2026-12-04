"""Run every script of this directory (the limit-map paper: The limit map of perpendicular beams in right triangles: rooms, scales and
finite points) in order, and check each one's verdict line and recorded output against the figures the paper prints; exit nonzero
if anything fails.

  python run_all.py            every measurement of Section 9 and Figure 1 (about twelve minutes)
  python run_all.py --full     also the whole tower census of the research run (selfsim_towers.py 200 2000: every G in (1/4, 1/2)
                               with q <= 200 and the towers over every finite seed with q <= 60; about fifteen minutes more)

The paper's proofs use no computation. The scripts are the research keepers, copied (see README.md), and four thin drivers; each
writes its record to data/ and the figure to figs/.
"""
import json
import os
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


def chk_atlas(out):
    d = load('finite_atlas_Q128.json')
    S, R = d['summary'], d['rows']
    G = [Fr(r['G']) for r in R]
    mid = [r for r in R if Fr(1, 4) < Fr(r['G']) < Fr(1, 2)]
    low = [r for r in R if Fr(r['G']) < Fr(1, 4)]
    high = [r for r in R if Fr(r['G']) > Fr(1, 2)]
    q4 = [r for r in R if Fr(r['G']) == Fr(1, 4)]
    high = [r for r in R if Fr(r['G']) >= Fr(1, 2)]
    nir = sum(1 for r in mid + q4 if not r['inrange'])
    mx = max(r['maxlev'] for r in R)
    return [(f'census, q <= 128 (every even q; odd q is never finite, Lemma 4.3): {S["finite"]} finite points of T_G (paper: 154)',
             S['finite'] == 154),
            (f'{len(mid) + len(q4)} in [1/4, 1/2) ({len(mid)} in the open interval, {len(q4)} at 1/4), of which {nir} not in range; '
             f'{len(low)} below 1/4; {len(high)} at or above 1/2 (paper: 87 in [1/4, 1/2), 29, 67, 0)',
             len(mid) + len(q4) == 87 and nir == 29 and len(low) == 67 and len(high) == 0),
            (f'highest level reached by a cell: {mx} (paper: 7)', mx == 7),
            (f'all have 4 | q: q mod 4 = {S["q_mod4"]}; every partition tiles (0, 1) exactly: {S["tiles_all"]}; '
             f'gaps open on both sides of every point (P1 fails: {len(S["P1_fail"])}), no overlap',
             set(S['q_mod4']) == {'0'} and S['tiles_all'] and not S['P1_fail'] and not S['overlap'] and len(G) == 154)]


def chk_gap(out):
    d = load('gap_alternation.json')
    S, R = d['summary'], d['rows']
    Ks = Counter(int(Fr(r['K'])) for r in R)
    return [(f'Theorems 5.1, 5.4 checked at the {S["points"]} points ({S["cells"]} cells, {S["junctions"]} junctions, {S["lines"]} lines): '
             f'fails {S["fails"]}; controls fire ({S["control_K_max_holds_at_defect"]} max-version, {S["control_signed_slope_mismatches"]} '
             'signed-slope mismatches)', S['ALL_OK'] and S['points'] == 154 and all(v == 0 for v in S['fails'].values())),
            ('the gaps alternate at all 154 (C5) and the total kink is an odd multiple of q/2 at all 154 (C6)',
             S['fails']['C5'] == 0 and S['fails']['C6'] == 0 and all(k % 2 == 1 for k in Ks)),
            (f'K = 1 at {Ks[1]} points; K takes the values {sorted(Ks)} (paper: 99; 1, 3, 5, 7, 9, 11, 13, 17, 19, 33)',
             Ks[1] == 99 and sorted(Ks) == [1, 3, 5, 7, 9, 11, 13, 17, 19, 33]),
            (f'number of kinked cells: {S["kinked_cells_hist"]} (paper: 1 at 134, 2 at 18, 3 at 2)',
             S['kinked_cells_hist'] == {'1': 134, '2': 18, '3': 2})]


def chk_eta(out):
    import ast
    a = next(l for l in out.split('\n') if l.startswith('(A)'))
    b = next(l for l in out.split('\n') if l.startswith('(B)'))
    ff = dict(ast.literal_eval(b.split('first failure at m*eta: ')[1]))
    nB = int(b.split(': ')[1].split(' finite points')[0])
    return [(f'remark after Corollary 5.2: eta = 1/(q A_*) exact at |G - G*| = eta at all {nB} points; first failure of the '
             f'identity at m eta, m: count = {ff} (paper: 154; fails at 2 eta at 98; within a factor 16)',
             nB == 154 and 'failures 0' in b and ff.get(2) == 98 and max(ff) <= 16),
            (f'Corollary 7.6 cell count on the class: {a.split(": ", 1)[1]}', 'failures 0' in a)]


def chk_towers(out):
    d = load('towers_overstep.json')
    return [(f'not in range, q <= 60, (1/4, 1/2): {", ".join(d["over_step_q60"])} (paper: 15/52, 19/56, 19/52, 13/32, 19/44)',
             sorted(d['over_step_q60'], key=Fr) == sorted(['15/52', '19/56', '19/52', '13/32', '19/44'], key=Fr)),
            (f'their predicted towers: {d["n"]} points, {d["has_predicted"]} with the predicted cells (paper: 140, none); '
             f'{d["n"] - d["finite"]} open at the cap, the mismatch decided at {d["mismatch_decided"]} of {d["n"]}; {d["parent_open"]} with a parent open at the seed cap',
             d['n'] == 140 and d['has_predicted'] == 0)]


def chk_above(out):
    S = load('above_half.json')['summary']
    ev, od = S['even'], S['odd']
    return [(f'above 1/2, even q: {ev["n"]} values of G (q <= {ev["qmax"]}), the launches of (e - 1, 1) that never close have measure '
             f'q x {ev["never_over_q"]} / q at every one; {ev["open"]} open (paper: exactly 2/q, 144 values, q <= 80)',
             ev['n'] == 144 and ev['qmax'] == 80 and ev['never_over_q'] == ['2'] and ev['open'] == 144),
            (f'controls: odd q, {od["n"]} values, all closed ({od["closed"]}); the model agrees with the exact leg walk '
             f'({ev["walk_mism"] + od["walk_mism"]} mismatches) and with split_fans ({ev["split_agree"] + od["split_agree"]}/'
             f'{ev["split_rows"] + od["split_rows"]})', od['closed'] == od['n'] and ev['walk_mism'] == 0 and od['walk_mism'] == 0
             and ev['split_agree'] == ev['split_rows'] and od['split_agree'] == od['split_rows'])]


def chk_upper(K, want):
    def f(out):
        d = load(f'upper_census_K{K}_Q500.json')
        S = d['summary']
        return [(f'upper strip of scale {K}, q <= 500: {S["finite_upper"]} finite points staying at the scale (levels <= K + 2), from '
                 f'{min(d["finite"], key=lambda g: Fr(g).denominator) if d["finite"] else "-"}...; {S.get("verdict_by_cap", 0)} G '
                 f'declared not finite at the cap (room normal form: open at all); census self-checks bad = {d["bad"]} (paper: {want})',
                 S['finite_upper'] == want and d['bad'] == [] and S.get('cap_nf_open', 0) == S.get('verdict_by_cap', 0))]
    return f


def steps(full):
    S = [('finite_atlas.py', ['128'], '"tiles_all": true', chk_atlas),
         ('gap_alternation.py', [], '"ALL_OK": true', chk_gap),
         ('count_eta.py', [], 'ALL_OK', chk_eta),
         ('towers_overstep.py', [], 'ALL OK', chk_towers),
         ('above_half.py', [], '"never_over_q"', chk_above),
         ('strip_census.py', ['0:300', '1:400', '2:500'], 'K=2 q<=500', None),
         ('recurring_tails.py', [], 'ALL OK', None)]
    for K, want in ((1, 21), (2, 12), (3, 8)):
        S.append(('upper_census.py', [str(K), '500'], None, chk_upper(K, want)))
    S.append(('fig_scales.py', [], 'wrote figs/fig0', None))
    if full:
        S.append(('selfsim_towers.py', ['200', '2000'], '"T2_n"', None))
    return S


def main():
    full = '--full' in sys.argv
    if os.path.exists(os.path.join(D, 'strip_census.json')):
        os.remove(os.path.join(D, 'strip_census.json'))       # strip_census.py appends to an existing record
    bad = []
    for script, args, verdict, post in steps(full):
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
            for line in p.stdout.split('\n'):
                if line.startswith('  ['):
                    print(line, flush=True)
        for label, c in (post(p.stdout) if post else []):
            print(f'  [{"ok" if c else "FAIL"}] {label}', flush=True)
            if not c:
                bad.append(label)
    print('ALL OK' if not bad else f'FAILED: {bad}')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
