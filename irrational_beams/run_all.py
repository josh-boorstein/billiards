"""Run every script of this directory in order, and check each one's verdict line and recorded output against the figures the papers
print; exit nonzero if anything fails. The directory serves two papers:

  the Theorem A note, "Irrational right triangles with finitely many perpendicular beams": the certified census (Section 5, Table 2,
      Appendix B; the counts of Section 1), Table 1, Remark 4.5(b), the second search of Section 5, the computations of Open problems
      1, 2 and 4 (Section 6) and Figures 1-5; and *checks* of steps of its hand proofs (Lemma 4.2, Lemma 4.4 with Theorem A(ST),
      Proposition 4.6 at m = 3), which are not part of those proofs;
  the correspondence paper (in preparation), "Non-degenerate finite points of a limit map lift to irrational right triangles with
      finitely many perpendicular beams": Theorem 4.4 at small denominators and Example 4.9 (Appendix A), the sets F_L of Section 6,
      Table 2 and the counts and exact computations of Section 7 (e_2 census, the five points with steps m + 1, (H5) at 13/32,
      Remark 7.1, the class), the effective thresholds of Proposition 4.5 and Remark 4.6 (Appendices A and B), and Figures 2-6
      (Figure 1 is the note's Figure 1).

  python run_all.py            (about 50 minutes on two cores) the census re-certified on a sample (the record's 5 uncertified points,
                               the 8 rational ones, every 60th other point) and its figures read from data/census_exact_all.json (the
                               exact census record, written by the --full run); one gluing re-analysed at a sample of 20 census
                               points and at the two s976 points, its tally read from the research records; the unit census read
                               from its research record and its 12 finite points certified; M_eff on a sample of 19; the class
                               check of Section 7 (strip_lift.py 1200) read from its research record data/strip_lift_record.json
  python run_all.py --full     every one of the 804 census points re-certified from scratch, one gluing at every census point and
                               every named point, M_eff at all 59 points and strip_lift.py 1200 (about nine hours: the census about
                               3.5 h on two cores, one gluing about 4.5 h on one, M_eff about 40 min, strip_lift about 6 min)
  python run_all.py --sweep    also re-run both searches first: the census sweep (x in [0.1, 0.9], dx = 2.5e-5, N = 5000; about an hour
                               more), whose points are then certified instead of the record's, and the second search of Section 5
                               (the coincidence censuses at K = 20 and the hardened certificates of their finite points; hours more),
                               and the unit census of Open problem 2 (unit_census.py 3 6 2), whose 12 finite points are then certified

Everything else runs in full in every mode. The census points' numerical thresholds (Remark 4.6) are read from the research record
data/lift_threshold_census.json (their selection needs research code not in the deposit).
The scripts are the research keepers, copied (see README.md and MANIFEST.md); each writes its record to data/ and its figure to figs/.
"""
import json
import math
import os
import subprocess
import sys
import time
from collections import Counter
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, 'data')


def load(name):
    with open(os.path.join(D, name)) as f:
        return json.load(f)


# ------------------------------------------------------------------------------------------------------------- the Theorem A note
def chk_firr_hand(out):
    d = load('firr_hand.json')
    hit = d['control_sign_change_old_bound']
    return [(f'check of the hand proof of Lemma 4.2: closed forms (J <= {d["closed_forms_Jmax"]}), the denominator bound q >= 2m(J+1) + 1 '
             f'attained at all {d["bound_rows"]} (m, J), m, J <= 12; the signs of Psi below pi/(2m(J+1)) in interval arithmetic, m <= '
             f'{d["signs_grid"][0]}, J <= {d["signs_grid"][1]}; control: with the weaker bound q >= 2mJ + 2 Psi changes sign at {len(hit)} '
             '(m, J), all with J even',
             d['closed_forms_Jmax'] == 12 and d['bound_rows'] == 132 and d['signs_grid'][:2] == [12, 16]
             and len(hit) == 88 and all(J % 2 == 0 for _, J in hit))]


RECORD = {'n2_4': dict(found=193, certified=193, rational=['2/3', '2/5', '4/5'], uncertified=[]),
          'n6': dict(found=611, certified=609, rational=['2/7', '4/7', '6/7', '8/15'], uncertified=[0.2446654957, 0.6729409541])}


def chk_census(mode):
    def f(out):
        S = load(f'census_summary_{mode}.json')
        res = [(f'{S["recertified"]} points re-certified from scratch, every one agreeing with the research record', S['disagreements'] == 0)]
        for k, want in RECORD.items():
            got = S[k]
            row = 'n = 2 and 4' if k == 'n2_4' else 'n = 6'
            res.append((f'{row}: {got["found"]} points found, {got["certified"]} certified (the record\'s counts by coincidence), rational '
                        f'x = {", ".join(got["rational"])}; irrational points all units, every branch count even; uncertified {got["uncertified"]}',
                        all(got[a] == b for a, b in want.items()) and got['irrational_all_units'] and got['all_even']))
        rat = sorted(S['n2_4']['rational'] + S['n6']['rational'], key=lambda s: float(Fraction(s)))
        res.append((f'Section 5: seven rational points certified, x = {", ".join(rat)}; two candidates uncertified, x = '
                    f'{", ".join(str(u) for u in S["n2_4"]["uncertified"] + S["n6"]["uncertified"])} (paper: 2/5, 2/3, 4/5, 2/7, 4/7, 6/7, '
                    '8/15; 0.2446654957, 0.6729409541)',
                    sorted(rat) == sorted(['2/5', '2/3', '4/5', '2/7', '4/7', '6/7', '8/15'])
                    and S['n2_4']['uncertified'] + S['n6']['uncertified'] == [0.2446654957, 0.6729409541]))
        if mode == 'sample':
            A = {round(float(r['x']), 9): r for r in load('census_exact_all.json')}
            smp = load('census_exact_sample.json')
            bad = [r['x'] for r in smp if not (A[round(float(r['x']), 9)]['minpoly'] == r['minpoly'] and
                                               A[round(float(r['x']), 9)]['CERTIFIED'] == r['CERTIFIED'] and
                                               A[round(float(r['x']), 9)]['n_exact'] == r['n_exact'])]
            res.append((f'the {len(smp)} re-certified points agree with the exact census record data/census_exact_all.json (minimal '
                        f'polynomial, certificate, n), which the figures below read: disagreements {bad}', not bad))
        return res
    return f


TABLE2 = {1: [0, 40, 39, 129, 141], 2: [0, 43, 0, 122, 37], 3: [1, 17, 0, 68, 0], 4: [1, 9, 0, 28, 0], 5: [0, 6, 0, 24, 0],
          6: [0, 12, 0, 20, 0], 7: [1, 7, 0, 14, 0], 8: [1, 5, 0, 11, 0], 9: [1, 6, 0, 11, 0]}


def chk_panel(out):
    d = load('census_by_panel.json')
    T = Counter({k: v for k, v in d['table'].items()})
    row = {m: [T[f'n2_m{m}_lo'] + T[f'n2_m{m}_hi'], T[f'n4_m{m}_lo'], T[f'n4_m{m}_hi'], T[f'n6_m{m}_lo'], T[f'n6_m{m}_hi']]
           for m in range(1, 10)}
    tot = [sum(row[m][i] for m in row) for i in range(5)]
    panels = sorted({int(k.split('_m')[1].split('_')[0]) for k in d['table']})
    hi_panels = sorted({int(k.split('_m')[1].split('_')[0]) for k, v in d['table'].items() if k.endswith('_hi') and v})
    p2hi = T['n2_m2_hi'] + T['n4_m2_hi'] + T['n6_m2_hi']
    out_range = d['panel1'] + p2hi
    rat = sorted(str(Fraction(x).limit_denominator(100)) for x, n, m in d['rational'])
    return [(f'Table 2, by panel m = 1..9 [n = 2, n = 4 (G < 1/2, G > 1/2), n = 6 (G < 1/2, G > 1/2)]: {[row[m] for m in range(1, 10)]}; '
             f'totals {tot}, {sum(tot)} certified irrational angles, each once (paper: Table 2, totals 5, 145, 39, 427, 178; 794)',
             row == TABLE2 and tot == [5, 145, 39, 427, 178] and sum(tot) == 794 == d['distinct_irrational'] and panels == list(range(1, 10))),
            (f'Sections 1 and 5: {d["panel1"]} in panel 1, {d["in_pi4_pi3"]} of them in (pi/4, pi/3), {p2hi} with G > 1/2 in panel 2; '
             f'{out_range} outside G < 1/2 of the panels m >= 2; G > 1/2 only in panels {hi_panels} (paper: 349, 180, 37; 386; panels 1 and 2)',
             d['panel1'] == 349 and d['in_pi4_pi3'] == 180 and p2hi == 37 and out_range == 386 and hi_panels == [1, 2]),
            (f'Section 5: every one a unit (census_by_panel.py asserts it), every n even; minimal polynomials of degrees '
             f'{d["degree_range_irrational"][0]} to {d["degree_range_irrational"][1]}; {tot[0] + tot[1] + tot[2]} irrational with n <= 4; '
             f'{len(rat)} rational points {rat} (paper: degrees 2 to 33; "the table\'s 189 irrational ones"; seven rational)',
             d['degree_range_irrational'] == [2, 33] and tot[0] + tot[1] + tot[2] == 189 and len(rat) == 7)]


MISSED = {'J=j=1 m=2', 'J=j=1 m=5', 'J=j=1 m=6', 'F J=3 m=3', 'F J=3 m=5', 'F J=3 m=8', 'ST j=2 m=8', 'W m=5'}


def chk_members(out):
    d = load('census_members.json')
    F = Counter(d['found'])
    split = [F['F J=2'] + F['F J=3'], F['J=j=1'], F['ST j=2'] + F['ST j=3'], F['W']]
    return [(f'Section 5: of the {d["in_range"]} members of Theorem A and Proposition 4.6 with n <= 6 in the census range (J, j <= 3, '
             f'm <= 9) the census finds {d["total_found"]} and misses {len(d["missed"])}: {d["missed"]} (paper: 44, 36, eight: F J = 1 at '
             'm = 2, 5, 6; J = 3 at m = 3, 5, 8; ST j = 2 at m = 8; W at m = 5)',
             d['in_range'] == 44 and d['total_found'] == 36 and set(d['missed']) == MISSED),
            (f'the 36: {split[0]} roots of (F) with J = 2, 3, {split[1]} with J = 1, {split[2]} of (ST) with j = 2, 3, {split[3]} of (W); '
             f'the other {d["certified_irrational"] - d["total_found"]} (paper: 13, 5, 12, 6; 758)',
             split == [13, 5, 12, 6] and d['certified_irrational'] - d['total_found'] == 758)]


TABLE1 = {('F', 2, 1): ('0.21679762', [1, -2, -1], []), ('F', 2, 2): ('0.23758298', [1, -6, 9, -2, 1], [0.3361]),
          ('F', 2, 3): ('0.24358892', [1, -10, 35, -50, 26, -4, -1], [0.1676, 0.5016]),
          ('F', 3, 2): ('0.16172185', [1, -10, 36, -57, 39, -9, 1], [0.3343]), ('F', 4, 3): ('0.12364154', 12, [0.1668, 0.5003]),
          ('ST', 3, 2): ('0.14615437', [1, -3, -1, 1], [0.5254]), ('ST', 5, 3): ('0.09189930', [1, -7, 16, -16, 8, -1], [0.3215, 0.6953]),
          ('W', 3, None): ('0.15111091', [1, -2, -4, 1], [0.1248]), ('W', 4, None): ('0.11684438', [1, -4, 2, -1, 1], [0.0587])}


def chk_examples(out):
    R = load('examples_table.json')
    res = []
    for r in R:
        a, mp_, ends = TABLE1[(r['family'], r['m'], r['J'])]
        trunc = f'{math.floor(r["alpha_over_pi"] * 1e8) / 1e8:.8f}'
        good_mp = r['minpoly'] == mp_ if isinstance(mp_, list) else r['degree'] == mp_
        res.append((f'Table 1, {r["family"]} {(r["m"], r["J"]) if r["J"] else r["m"]}: alpha/pi = {r["alpha_over_pi"]} (8 digits {trunc}), minimal '
                    f'polynomial {r["minpoly"] if r["degree"] < 12 else "of degree " + str(r["degree"])}, inner fan ends {r["ends"][1:-1]} '
                    f'(paper: {a}, {mp_ if isinstance(mp_, list) else "degree 12"}, {ends or "none"})',
                    trunc == a and good_mp and r['ends'][1:-1] == ends))
    res.append((f'Table 1: {len(R)} rows; the minimal polynomials agree with the certified census at the {sum(r["in_census"] for r in R)} '
                'angles it has (examples_table.py asserts it)', len(R) == 9))
    return res


def chk_opA(out):
    R = load('op_checks_A.json')
    ctrl = [r for r in R if r['control']]
    edge = [r for r in R if not r['control'] and abs(r['G'] - 0.5) < 1e-9]
    inner = [r for r in R if not r['control'] and abs(r['G'] - 0.5) >= 1e-9]
    gap = max(1 - r['covered'] for r in inner if r.get('covered') is not None) if inner else 1
    jm = sorted((r['j'], r['m']) for r in inner)
    return [(f'Remark 4.5(b): {len(inner)} roots of (ST) inside the window with m < j <= 12, at (j, m) = {jm}; a floating-point trace finds '
             f'n finite at {sum(1 for r in inner if r["float_finite"])} of them, and leaves unresolved pieces of total width at most '
             f'{gap:.2e} (paper: 18 roots, among them (5, 2), (7, 3), (9, 4); total width below 5e-6)',
             len(inner) == 18 and not any(r['float_finite'] for r in inner) and gap < 5e-6 and {(5, 2), (7, 3), (9, 4)} <= set(jm)),
            (f'besides: {len(edge)} roots at the window end alpha = pi/(2m+1) (rational, not in the open window), at (j, m) = '
             f'{sorted((r["j"], r["m"]) for r in edge)}; control m = j + 1: {sum(1 for r in ctrl if r.get("certified") and r["n"] == 2 * r["j"])}/'
             f'{len(ctrl)} certified exactly with n = 2j', len(ctrl) == 10 and all(r.get('certified') and r['n'] == 2 * r['j'] for r in ctrl))]


def chk_wfL(out):
    rows = {}
    for line in out.split('\n'):
        if line.startswith('L='):
            L = int(line[2:line.index(':')])
            n = int(line.split('m=3..200: ')[1].split(';')[0])
            lo, hi = (float(v) for v in line.split('B range ')[1].split('..'))
            rows[L] = (n, lo, hi)
    return [(f'Open problem 4: with (m-2)^(2l) in place of (m-2)^4, sign changes of the gluing equation in the windows of the 198 panels '
             f'm = 3..200: {[rows[L][0] for L in range(3, 7)]} for l = 3..6 (wf_L.py counts them over all panels together), and at those roots B < 1 (B from {min(rows[L][1] for L in range(3, 7)):.4f} '
             f'to {max(rows[L][2] for L in range(3, 7)):.4f}); l = 1, 2 (Theorem A(ST) j = 2, Proposition 4.6): B from {rows[1][1]:.4f} to '
             f'{rows[1][2]:.4f}, {rows[2][1]:.4f} to {rows[2][2]:.4f} (paper: every case checked, m <= 200, 3 <= l <= 6; B < 1)',
             all(rows[L][0] == 198 and rows[L][2] < 1 for L in range(3, 7)))]


def chk_shapes(out):
    d = load('shapes.json')
    return [('Section 5, last paragraph: of the 192 certified angles with n <= 4, 6 single fans, 184 = (m, m) + one palindromic fan, '
             '2 resolved in part', d['angles'] == 192 and d['counts'] == {'single': 6, 'resolved': 184, 'partial': 2})]


# ------------------------------------------------------------------------------------------------------ the correspondence paper
def chk_effective(name):
    def f(out):
        R = load(name)
        src = Counter(r['src'] for r in R)
        nK = sum(v for k, v in src.items() if k.startswith('K'))
        ratios = [r['ratio'] for r in R if r['ratio'] is not None]
        e2 = [r['e2_matches_s979'] for r in R if r['src'] == 'fam']
        m38 = sorted({r['M_eff'] for r in R if r['name'] in ('ST2', '3/8')})
        cls = [r for r in R if r['src'].startswith('K')]
        return [(f'Remark 4.6 ({name}): M_eff at {len(R)} non-degenerate points -- {src["fam"]} named families (ten of the twelve of '
                 f'Appendix A), {src["s990"]} points of (1/6, 1/4), {nK} class points at K = -1..2 (paper: 59 = 10 + 25 + 24)',
                 len(R) == 59 and src['fam'] == 10 and src['s990'] == 25 and nK == 24
                 and sorted(k for k in src if k.startswith('K')) == ['K-1', 'K0', 'K1', 'K2']),
                (f'every M_eff >= the numerical threshold ({sum(r["sound"] for r in R)}/59); the control -- remainder bounds against the '
                 f'exact values at 50 digits, panels M_eff, M_eff + 4, ..., M_eff + 40 and m = 1000 -- never exceeded (worst ratio '
                 f'{max(r["bound_worst_ratio"] for r in R):.8f} <= 1); e_2 equal to lift_check.py\'s at {sum(1 for x in e2 if x)}/10 families',
                 all(r['sound'] for r in R) and all(r['bound_worst_ratio'] <= 1 for r in R) and e2 == [True] * 10),
                (f'M_eff / numerical threshold from {min(ratios):.2f} to {max(ratios):.2f} (paper: between 1.65 and 7.53); M_eff at 3/8 = '
                 f'{m38} (paper: 5)', f'{min(ratios):.2f}' == '1.65' and f'{max(ratios):.2f}' == '7.53' and m38 == [5]),
                (f'on the class: numerical threshold = 1 - min delta at {sum(r["M_true"] == r["mmin"] for r in cls)}/{len(cls)} points '
                 '(paper: at every point tested)', len(cls) == 24 and all(r['M_true'] == r['mmin'] for r in cls))]
    return f


def chk_thresholds(rec_fam, rec_cen):
    def f(out):
        F, C = load(rec_fam), [r for r in load(rec_cen) if 'skipped' not in r]
        Ff = [r for r in F if 'M_true' in r]
        st2 = next(r for r in Ff if r['name'] == 'ST2')
        cen_panels = all(r['m_first'] <= 150 for r in C)
        return [(f'Remark 4.6, numerical thresholds ({rec_fam}, {rec_cen}): {len(Ff)} families (panels m <= 400 and 600, 1000, 3000, '
                 f'10000), {len(C)} census points (m <= 150 and 300, 1000, 3000); control ST2 = Theorem A(ST) j = 2: threshold {st2["M_true"]} '
                 f'(proved: 3); control: e moved off the gluing root fails at every point, at the panels where it is tested (m = 50, 400, 3000; census m = 40, 1000)',
                 len(Ff) == 10 and len(C) == 49 and st2['M_true'] == 3 and cen_panels
                 and not any(any(r['perturbed_pass']) for r in Ff + C))]
    return f


def chk_predict(name):
    def f(out):
        R = load(name)
        d = [r['M_pred'] - r['M_true'] for r in R]
        return [(f'Remark 4.6, second-order prediction ({name}): at the {len(R)} census points M_pred = threshold at {d.count(0)}, off by '
                 f'one at {sum(1 for x in d if abs(x) == 1)}, worse at {sum(1 for x in d if abs(x) > 1)} (paper: to within one panel)',
                 len(R) == 49 and all(abs(x) <= 1 for x in d))]
    return f


# ------------------------------------------------------------------- the correspondence paper, v1.10 additions (Sections 6, 7, Figures 2-6)
Fr = Fraction


def _e2_exact():
    """exact e_2 by G* from the records: e2_census.json (strict non-degenerate q <= 60), lift_check.json (the twelve q <= 24, among
    them 3/16 and 1/16 through (H5)), overstep_lift.json (steps m + 1); 29/60 = (ST) j = 15 by Corollary 5.3's closed form."""
    E = {r['G']: Fr(r['e2']) for r in load('e2_census.json')['rows'] if r.get('e2') not in (None, 'None')}
    lc = load('lift_check.json')
    est = {f['name']: Fr(f['estar']) / 2 for f in lc['families'] if f.get('estar')}
    for r in lc['second_order']:
        E.setdefault(str(est[r['name']]), Fr(r['e2']))
    for r in load('overstep_lift.json')['points']:
        if r.get('e2'):
            E[r['G']] = Fr(r['e2'])
    j = 15
    E.setdefault('29/60', Fr((4 * j * j - 1) * (2 * j * j + 1), 48 * j ** 3))
    return E


def chk_e2census(out):
    d = load('e2_census.json')
    so = {Fr(f['estar']) / 2: f['name'] for f in load('lift_check.json')['families'] if f.get('estar')}
    lc = {r['name']: r['e2'] for r in load('lift_check.json')['second_order']}
    rows = [r for r in d['rows'] if 'e2' in r or 'error' in r]
    err = [r['G'] for r in rows if 'error' in r]
    small = [(r['G'], r['e2'], lc[so[Fr(r['G'])]]) for r in rows if 'e2' in r and Fr(r['G']) in so]
    return [(f'Section 7: e_2 exactly at the {len(rows)} in-range points with q <= 60 that pass the strict check: nonzero at '
             f'{d["e2_nonzero"]}; no solution at {err} (29/60 = (ST) j = 15, where Corollary 5.3 gives e_2 = {_e2_exact()["29/60"]} != 0); with 3/16, '
             '1/16 (Appendix A) and the four L+ points: no non-degenerate point with e_2 = 0 (paper: "at these 34 points")',
             len(rows) == 28 and d['e2_nonzero'] == 27 and err == ['29/60']),
            (f'control: at the {len(small)} of them with q <= 24, e_2 equal to lift_check.py\'s second_order: '
             f'{sum(a == c for _, a, c in small)}/{len(small)}', len(small) == 10 and all(a == c for _, a, c in small))]


def chk_overstep(out):
    d = load('overstep_lift.json')
    P = {r['G']: r for r in d['points']}
    four = ['15/52', '19/56', '19/52', '19/44']
    ok4 = all(P[g]['max_delta'] == 1 and P[g]['check']['ok'] and Fr(P[g]['e2']) != 0 and P[g]['panels'][-1].get('fans_are_shapes')
              for g in four)
    return [(f'Section 7, the five points with steps of size m + 1: {four} non-degenerate (Theorem 4.4\'s check), e_2 = '
             f'{[P[g]["e2"] for g in four]}, the partition at the gluing root finite with these fans at m = 24 (floating point); 13/32 '
             f'fails the check (degenerate ends {P["13/32"]["degenerate"]}) and its own fans are not the partition in any of m = 6, 10, 16, 24; '
             'control 3/40 at m = 16 (paper: "of which four lift", Table 2 L+ ⊕ D+)',
             ok4 and not P['13/32']['check']['ok'] and not any(p.get('fans_are_shapes') for p in P['13/32']['panels'])
             and d['control']['panels'][2].get('fans_are_shapes'))]


def chk_h5(out):
    blocks = {}
    for line in out.split('\n'):
        if line.startswith('====='):
            cur = line.split()[1]; blocks[cur] = []
        elif line.strip().startswith('pair'):
            blocks[cur].append(line.strip())
    def find(G, A, O):
        return next((l for l in blocks.get(G, []) if l.startswith(f'pair {A} {O} ')), '')
    l13 = find('13/32', 'A t30>-1', 'O p9')
    l3, l1 = find('3/16', 'A t10>-1', 'O p1'), find('1/16', 'A t14>-1', 'O p2')
    return [(f'Section 7: at 13/32 the gluing end 1/8 has an A-graze and two O-grazes tight (A t30, O p9, O p22); with the (H3) pair '
             f'(t30, p9): {l13.split("|")[0].strip()}, third constraint O p22 alpha^2-coefficient -19769/10240 < 0, so (H5) fails (paper: -19769/10240)',
             "gamma' 80" in l13 and "'O p22': ('0', '-19769/10240')" in l13),
            ("control (Appendix A, same instrument): 3/16 pair (t10, p1) gamma' 24, third constraint A t4 at 73/256 = 2 * 73/512 in the "
             "cleared form (an A-graze is cleared by 2 cos psi); 1/16 pair (t14, p2) gamma' 40, A t4 at 23/256 = 2 * 23/512 (paper: 73/512, 23/512)",
             "gamma' 24" in l3 and "'A t4>-1': ('0', '73/256')" in l3 and "gamma' 40" in l1 and "'A t4>-1': ('0', '23/256')" in l1)]


TABLE_Q60 = {'1/60': (10, 'L', '0.0112', '4.10'), '7/24': (14, 'L', '0.1234', '5.2'), '1/40': (8, 'L', '0.01688', '4.10'),
             '13/44': (34, 'L', '0.1346', '5.2'), '1/24': (6, 'L', '0.02836', '4.10'), '19/56': (16, 'L+', '0.004907', ''),
             '1/16': (14, 'L5', '0.03467', ''), '19/52': (30, 'L+', '-0.08387', ''), '3/40': (38, 'F', '---', ''),
             '3/8': (6, 'L', '0.3516', '5.3'), '1/12': (4, 'L', '0.05787', '4.10'), '17/44': (26, 'L', '0.327', '5.2'),
             '3/32': (18, 'L', '0.07077', '5.2'), '13/32': (34, 'D+', '---', ''), '5/52': (38, 'L', '0.07892', '5.2'),
             '5/12': (10, 'L', '0.5131', '5.3'), '9/52': (34, 'G', '---', ''), '19/44': (30, 'L+', '0.2073', ''),
             '7/40': (26, 'G', '---', ''), '7/16': (14, 'L', '0.6768', '5.3'), '5/28': (18, 'G', '---', ''),
             '9/20': (18, 'L', '0.8415', '5.3'), '3/16': (10, 'L5', '-0.1768', ''), '11/24': (22, 'L', '1.007', '5.3'),
             '5/24': (6, 'L', '-0.04832', ''), '13/28': (26, 'L', '1.173', '5.3'), '11/52': (74, 'G', '---', ''),
             '15/32': (30, 'L', '1.339', '5.3'), '13/60': (16, 'L', '0.01082', ''), '17/36': (34, 'L', '1.505', '5.3'),
             '7/32': (26, 'F', '---', ''), '19/40': (38, 'L', '1.671', '5.3'), '9/40': (62, 'G', '---', ''),
             '21/44': (42, 'L', '1.837', '5.3'), '1/4': (2, 'L', '0.1875', '4.10'), '23/48': (46, 'L', '2.003', '5.3'),
             '15/56': (30, 'L', '0.002665', '5.2'), '25/52': (50, 'L', '2.17', '5.3'), '11/40': (22, 'L', '0.05481', '5.2'),
             '27/56': (54, 'L', '2.336', '5.3'), '15/52': (30, 'L+', '0.09605', ''), '29/60': (58, 'L', '2.503', '5.3')}   # Table 2, as printed


def chk_table(out):
    import re
    got = {}
    for line in open(os.path.join(D, 'tab_q60.tex')):
        if not line.startswith('$\\frac'):
            continue
        c = [x.strip() for x in line.strip().rstrip('\\').split('&')]
        for i in (0, 5):
            if c[i]:
                g = re.match(r'\$\\frac\{(\d+)\}\{(\d+)\}\$', c[i])
                got[f'{g[1]}/{g[2]}'] = (int(c[i + 1]), c[i + 2].replace('$^+$', '+'), c[i + 3].strip('$'), c[i + 4])
    st = Counter(v[1] for v in got.values())
    cen = {r['G']: r for r in load('limit_census_Q60.json')}
    over = {r['G']: r for r in load('overstep_lift.json')['points']}
    hits = {g: max(r['hits']) for g, r in cen.items()} | {g: max(r['hits']) for g, r in over.items()}
    E = _e2_exact()
    e2bad = [g for g, v in got.items() if v[1].startswith('L') and f'{float(E[g]):.4g}' != v[2]]
    nd = [g for g, v in got.items() if v[1].startswith('L')]
    by = Counter(v[3] for g, v in got.items() if v[1].startswith('L'))
    other = sorted((g for g in nd if not got[g][3]), key=Fr)
    deg = sorted((g for g, v in got.items() if not v[1].startswith('L')), key=Fr)
    return [(f'Table 2: the generated data/tab_q60.tex equals the printed table, row for row ({len(got)} rows): {got == TABLE_Q60}',
             got == TABLE_Q60),
            (f'Table 2 from the records: {len(cen)} in range (limit_census.py) + {len(over)} with steps m + 1 (overstep_lift.py) = '
             f'{len(got)}; ell_max equal to the records\' largest hit counts at {sum(hits[g] == got[g][0] for g in got)}/{len(got)}; e_2 '
             f'(4 significant figures) equal to the exact values of e2_census.py / lift_check.py / overstep_lift.py at all non-degenerate '
             f'rows, mismatches {e2bad}', len(cen) == 37 and len(over) == 5 and len(got) == 42 and set(got) == set(hits)
             and all(hits[g] == got[g][0] for g in got) and not e2bad),
            (f'Section 7: status counts {dict(st)}; {len(nd)} non-degenerate, of them {by["4.10"]} corners, {by["5.3"]} (ST) points, '
             f'{by["5.2"]} other class points = {by["4.10"] + by["5.3"] + by["5.2"]} proved; the other {len(other)}: {other}; {len(deg)} '
             f'degenerate, all below 1/4 except {[g for g in deg if Fr(g) >= Fr(1, 4)]} (paper: 42 = 37 + 5; 34; 26 = 5 + 14 + 7; 1/16, '
             '3/16, 5/24, 13/60 and the four with steps m + 1; eight degenerate, all below 1/4 except 13/32)',
             st == Counter({'L': 28, 'L5': 2, 'L+': 4, 'F': 2, 'G': 5, 'D+': 1}) and len(nd) == 34
             and (by['4.10'], by['5.3'], by['5.2']) == (5, 14, 7)
             and other == sorted(['1/16', '3/16', '5/24', '13/60', '15/52', '19/56', '19/52', '19/44'], key=Fr)
             and len(deg) == 8 and [g for g in deg if Fr(g) >= Fr(1, 4)] == ['13/32'])]


FL_PRINTED = {2: ['1/4'], 4: ['1/12'], 6: ['1/24', '5/24', '3/8'], 8: ['1/40'], 10: ['1/60', '5/64', '3/16', '5/12'],
              12: ['1/84', '13/64'], 14: ['1/112', '1/16', '17/72', '7/24', '7/16'], 16: ['1/144', '5/128', '13/60', '19/56'],
              18: ['1/180', '3/32', '5/28', '27/76', '9/20'], 20: ['1/220', '25/108']}      # Section 6: F_L = F_{L-2} plus these


def chk_FL(out):
    d = load('FL_list.json')
    FL = {int(L): set(v) for L, v in d['FL'].items()}
    want, acc = {}, set()
    for L in range(1, 21):
        acc |= set(FL_PRINTED.get(L, [])); want[L] = set(acc)
    rows = {r['G']: r for r in d['rows']}
    E = _e2_exact()
    for g, r in rows.items():
        if r.get('e2') not in (None, 'None'):
            E.setdefault(g, Fr(r['e2']))
    deg = sorted(g for g, r in rows.items() if r['class'] == 'degenerate')
    nd_bad = [g for g in rows if g not in deg and not (g in E and E[g] != 0)]
    cen = {r['G'] for r in load('limit_census_Q60.json')}
    over = {r['G']: r for r in load('overstep_lift.json')['points']}
    md = {g: (over[g]['max_delta'] if g in over else (0 if g in cen else r.get('max_delta'))) for g, r in rows.items()}
    plus = sorted((g for g, v in md.items() if v == 1), key=Fr)
    corners = all(rows[str(Fr(1, 2 * J * (J + 1)))]['maxhits'] == 2 * J for J in range(1, 11))
    st = all(rows[str(Fr(1, 2) - Fr(1, 4 * j))]['maxhits'] == 4 * j - 2 for j in range(2, 6))
    return [(f'Section 6: F_L for L <= 20 from the exact atlas (tg_atlas, {d["n_closed"]} closed cells, {d["n_vertex_e"]} vertex '
             f'abscissae; every cell has an even number of hits: {d["all_ell_even"]}): equal to the printed lists at every L: '
             f'{all(FL[L] == want[L] for L in range(1, 21))}; |F_20| = {len(FL[20])}',
             all(FL[L] == want[L] for L in range(1, 21)) and d['all_ell_even']),
            (f'controls: every in-range q <= 60 point and over-step point with at most 20 hits found with its hit count, none above 1/2, '
             f'4 | q throughout: {d["controls"]}', not any(d['controls'].values())),
            (f'the corners 1/(2J(J+1)) enter at L = 2J (J <= 10): {corners}; the (ST) limits 1/2 - 1/(4j) at L = 4j - 2 (j <= 5): {st}',
             corners and st),
            (f'every point of F_20 except {deg} (cells with {rows["5/28"]["hits"]} hits) non-degenerate with e_2 != 0 (exceptions {nd_bad}); '
             f'steps of size m + 1 at {plus}; so A_L = F_L for L <= 17 and the gap first at L = 18; F_8 = {sorted(FL[8], key=Fr)}, all six '
             'non-degenerate (paper: all but 5/28 (2, 14, 18 hits); 13/64, 19/56, 27/76; L <= 17; the four-beam family at a point of F_8)',
             deg == ['5/28'] and sorted(rows['5/28']['hits']) == [2, 14, 18] and not nd_bad and plus == ['13/64', '19/56', '27/76']
             and len(FL[8]) == 6 and '1/4' in FL[8] and all(g not in deg for g in FL[8]))]


def chk_gap(out):
    d = load('gap_5_28.json')
    A = d['A']
    rows = A['rows']
    lim = A['m2gap_limit_float']
    last = rows[-1]
    return [(f'Remark 7.1: at 5/28 the first-order gap {A["first_order_gap"]} alpha^2, least at (e - e*)/alpha^2 = {A["e2"]} (paper: '
             '6705/5488, -29325/76832)', A['first_order_gap'] == '6705/5488' and A['e2'] == '-29325/76832'),
            (f'the exact gap at the best angle, m = {rows[0]["m"]}..{last["m"]} ({len(rows)} panels): m^2 * gap from {rows[0]["m2gap"]:.3f} '
             f'to {last["m2gap"]:.3f}, decreasing to the first-order limit 6705 pi^2/21952 = {lim:.4f} (paper: computed for m <= 40, agrees)',
             last['m'] == 40 and all(a['m2gap'] > b['m2gap'] > lim for a, b in zip(rows, rows[1:])) and abs(last['m2gap'] - lim) / lim < 0.03),
            (f'the beams next to the middle cell: the limit itinerary from hit 13 (step {d["C"]["step13"]}) never closes (closes_at '
             f'{d["C"]["closes_at"]}; period {d["Cprime"]["period"]} from hit {d["Cprime"]["from_hit"]}, translation {d["Cprime"]["translation"]}) '
             '(paper: "a limit itinerary that never closes")', d['C']['closes_at'] is None and d['Cprime']['period'] == 4)]


def chk_strip(name, n_want):
    KEYS = ['nf_finite', 'chain_ok', 'pb_match', 'inv', 'finite', 'L_ok', 'glue_is_lowest_climb', 'pair_ok', 'gprime_ok', 'in_range',
            'word_ok', 'ell_ok', 'bounds_ok', 'tight_iff_X1', 'e2_nonzero', 'cong_2q', 'cong_q', 'q_ndiv', 'P_ok']

    def f(out):
        d = load(name)
        R = d['rows']
        tot = {k: sum(1 for r in R if r.get(k) is True) for k in KEYS}
        neg = [r for r in R if r.get('e2') and Fr(r['e2']) < 0]
        row = all(r['cf'][0] == 5 and len(r['cf']) == 4 and r['cf'][1] == 1 and r['cf'][3] == 2 for r in neg)
        sy = [r for r in R if 'e2_sympy_ok' in r]
        return [(f'Section 7, on the class ({name}): {len(R)} points with q <= {d["Qmax"]}, K = {sorted({r["K"] for r in R})}; all 19 '
                 f'checks of the proof of Theorem 5.2 at every point: {all(v == len(R) for v in tot.values())}; kink by exact second '
                 f'differences (P) at {tot["P_ok"]}/{len(R)}; e_2 closed form = sympy second_order at {sum(r["e2_sympy_ok"] for r in sy)}/{len(sy)} (q <= 110)',
                 len(R) == n_want and all(v == len(R) for v in tot.values()) and all(r['e2_sympy_ok'] for r in sy)),
                (f'e_2 negative at {len(neg)}, all on the row xi = [5; 1, a, 2], a = {sorted(r["cf"][2] for r in neg)} (paper: 307 points, '
                 'q <= 1200, 0 <= K <= 5; negative at 13, all on [5; 1, a, 2] with a large)', len(neg) == 13 and row),
                (f'controls: (c1) upper-strip points of scale 1 pass Theorem 4.4\'s check at {sum(x["L_ok"] for x in d["control_c1"])}/'
                 f'{len(d["control_c1"])}; (c2) the congruence without the prefix term at {sum(1 for r in R if r.get("ctrl_noprefix"))}/{len(R)}; '
                 f'(c3) the reduced wrap count at {sum(1 for r in R if r.get("ell_reduced_ctrl"))}/{len(R)}',
                 0 < sum(x['L_ok'] for x in d['control_c1']) < len(d['control_c1'])
                 and not any(r.get('ctrl_noprefix') or r.get('ell_reduced_ctrl') for r in R))]
    return f


def chk_km1(out):
    R = load('strip_lift_km1.json')
    e2 = {r['G']: r.get('e2') for r in R}
    keys = ['nf_finite', 'chain_ok', 'finite', 'L_ok', 'glue_is_lowest_climb', 'gprime_ok', 'in_range', 'word_ok', 'ell_ok', 'e2_nonzero', 'P_ok']
    return [(f'Section 7, on the class at K = -1 (strip_lift_km1.json): {len(R)} points with q <= 300; kink by exact second differences '
             f'(P) at {sum(1 for r in R if r.get("P_ok"))}/{len(R)}, e_2 != 0 at {sum(1 for r in R if r.get("e2_nonzero"))}/{len(R)}; '
             f'together with the 307 of K = 0..5: {len(R) + 307} points (paper: "several hundred points of the class with -1 <= K <= 5"); '
             f'q_ndiv at {sum(1 for r in R if r.get("q_ndiv"))}/{len(R)} and pair_ok (the K >= 0 form of the pair) at '
             f'{sum(1 for r in R if r.get("pair_ok"))}/{len(R)}, as in the research record',
             len(R) == 190 and all(all(r.get(k) for k in keys) for r in R)),
            (f'Section 5: e_2 = {e2.get("3/8")} at theta* = 1/2 (G* = 3/8) and {e2.get("19/72")} at theta* = 17/18 = [0; 1, 17] (G* = 19/72) '
             '(paper: 45/128, -12473/279936)', e2.get('3/8') == '45/128' and e2.get('19/72') == '-12473/279936')]


def _last_dict(out):
    import ast
    line = [l for l in out.split('\n') if l.startswith('{') or l.startswith('[(')][-1]
    return ast.literal_eval(line.replace('np.float64(', '(')) if 'np.float64' in line else ast.literal_eval(line)


def chk_fig_dictionary(out):
    d = _last_dict(out)
    return [(f'Figure 2: Theorem A(ST) j = 2 at m = 4, launch s = 0.3: step offsets {d["delta"]} (steps m, m-1, m-2, m-2, m-1, m), '
             f'closing at hit {len(d["delta"])}; levels {d["mus"]} (paper: steps m, m - 1, m - 2, m - 2, m - 1, m; hit 6 perpendicular; fold at step 5)',
             d['delta'] == [0, -1, -2, -2, -1, 0])]


def chk_fig_kink(out):
    d = _last_dict(out)
    return [(f'Figure 3: (a) at e* = 9/46 {d["cells_at_estar"]} cells, lower ends {d["cell_lows"]} (the second at 9/23 = 0.391); (b) 5/28, '
             f'm = 12: least gap {d["min_gap_m12"]:.4f} (gap_5_28.py at its best angle: {d["s1104_min_gap_m12"]:.4f}) (paper: six cells, '
             'the gluing cell from 9/23; least gap about 0.023)',
             d['cells_at_estar'] == 6 and d['cell_lows'][1] == round(9 / 23, 3) and round(d['min_gap_m12'], 3) == 0.023)]


def chk_fig_fourbeam(out):
    rows = _last_dict(out)
    big = [r for r in rows if r[0] >= 10]
    return [(f'Figure 5: (m, alpha/pi, G, lower-fan width b, b m^2, (G - 1/4) m^2) = {rows}; for m >= 10 b m^2 within 0.01 of 0.81 and '
             '(G - 1/4) m^2 = 0.43 to two decimals (paper: width about 0.81/m^2; (G(m) - 1/4) m^2 about 0.43)',
             all(abs(r[4] - 0.81) < 0.01 and round(r[5], 2) == 0.43 for r in big))]


def chk_fig_paramline(out):
    d = _last_dict(out)
    return [(f'Figure 6: {d["class_points"]} class points with q <= 120 (all on bottom strips, asserted), the {d["census"]} in-range census '
             f'points, {d["lifts"]} of them non-degenerate (fig_paramline.py asserts 30 + 2 F + 5 G)',
             d['census'] == 37 and d['lifts'] == 30)]


def chk_lines(out):
    """the check lines a script prints itself ('  [ok] ...'), echoed into run_all's output."""
    return [(line.split('] ', 1)[1], line.startswith('  [ok]')) for line in out.split('\n') if line.startswith('  [ok]') or line.startswith('  [FAIL]')]


def steps(full, sweep):
    mode = 'all' if (full or sweep) else 'sample'
    N = [('# the Theorem A note',),
         ('prop_w_m3.py', [], 'ALL OK', None),
         ('firr_hand.py', [], 'control fires at', chk_firr_hand),
         ('st_unimodal.py', [], 'no root at m = j (j = 2..40)', None)]
    if sweep:
        for lo in ('0.1', '0.2', '0.3', '0.4', '0.5', '0.6', '0.7', '0.8'):
            hi = str(round(float(lo) + 0.1, 1))
            N.append(('census_sweep.py', ['sweep', lo, hi, '0.000025', '5000', '2'], None, None))
            N.append(('census_retest.py', [f'data/s977_connection_census_{lo}_{hi}.json'], 'finite (C0.test)', None))
    N.append(('census_exact.py', [mode] + (['--sweep'] if sweep else []), 'ALL OK', chk_census(mode)))
    if not sweep:
        N.append(('shapes.py', [mode], 'ALL OK', chk_shapes))
    N += [('census_by_panel.py', [], 'total', chk_panel),
          ('census_members.py', [], "'total_found'", chk_members),
          ('examples_table.py', [], None, chk_examples),
          ('op_checks.py', ['A', '12'], None, chk_opA)]
    if sweep:
        N += [('coincidence_census.py', ['20', '2'], 'finite of', None),
              ('census_ext.py', ['20', '2'], 'DONE', None),
              ('exact_partition.py', ['census', 'data/s973_coincidence_census_K20.json'], None, None, {'HARDENED_TAG': '1'})]
    N.append(('second_search.py', [], 'ALL OK', chk_lines))
    if full:
        N += [('one_gluing.py', ['census'], None, None), ('one_gluing.py', ['named'], None, None),
              ('gluing_check.py', ['--full'], 'ALL OK', chk_lines)]
    else:
        N += [('one_gluing.py', ['census', '0', '20'], None, None), ('gluing_check.py', [], 'ALL OK', chk_lines)]
    if sweep:
        N.append(('unit_census.py', ['3', '6', '2'], 'DONE', None))
    N.append(('unit_certify.py', [], 'ALL OK', chk_lines))
    N += [('wf_L.py', [], 'L=6:', chk_wfL),
          ('fig1_frame.py', [], 'hit 1 on S_3', None),
          ('fig_tiling.py', [], 'W  alpha/pi', None),
          ('fig_zigzag.py', [], 'alpha/pi', None),
          ('fig_eta.py', [], 'alpha/pi =', None),
          ('fig_staircase.py', [], 'steps', None)]
    C = [('# the correspondence paper (in preparation)',),
         ('lift_check.py', [], 'ALL ASSERTIONS HOLD', None),
         ('lift_twelve.py', [], 'ALL OK', chk_lines),
         ('limit_census.py', ['60'], 'data/limit_census_Q60.json', None),
         ('limit_points.py', [], 'ALL OK', chk_lines),
         ('e2_census.py', [], "'strict_nondeg': 28", chk_e2census),
         ('overstep_lift.py', [], 'wrote data/overstep_lift.json', chk_overstep),
         ('h5_check.py', [], '===== 13/32', chk_h5),
         ('table_q60.py', [], 'tab_q60.tex', chk_table),
         ('FL_list.py', ['20'], "'LMAX': 20", chk_FL),
         ('gap_5_28.py', [], 'wrote data/gap_5_28.json', chk_gap)]
    if full:
        C.append(('strip_lift.py', ['1200'], 'wrote data/strip_lift.json', chk_strip('strip_lift.json', 307)))
    else:
        C.append(('data/strip_lift_record.json (the research record of strip_lift.py 1200; --full recomputes it)', None, None, chk_strip('strip_lift_record.json', 307)))
    C += [('strip_lift_km1.py', [], 'secs', chk_km1),
          ('lift_threshold.py', [], 'CONTROL ST2 (paper A: every m >= 3): PASS',
           chk_thresholds('lift_threshold.json', 'lift_threshold_census.json')),
          ('threshold_predict.py', [], 'match', chk_predict('threshold_predict.json'))]
    if full:
        C.append(('effective_M.py', [], 'sound 59 / 59 ; bound respected 59 / 59 ; e2 matches 10 of 10', chk_effective('effective_M.json')))
    else:
        C.append(('effective_M_sample.py', [], 'ALL OK', chk_effective('effective_M_record.json')))
    C += [('figures.py', [], 'ALL OK', None),
          ('fig_dictionary.py', [], "'max_dev'", chk_fig_dictionary),
          ('fig_kink.py', [], "'cells_at_estar'", chk_fig_kink),
          ('fig_fourbeam.py', [], '[(3,', chk_fig_fourbeam),
          ('fig_paramline.py', [], "'out': 'figs/fig_paramline.pdf'", chk_fig_paramline)]
    return N + C


def main():
    full, sweep = '--full' in sys.argv, '--sweep' in sys.argv
    bad = []
    t_all = time.time()
    for st in steps(full, sweep):
        if len(st) == 1:
            print(f'##### {st[0][2:]}', flush=True)
            continue
        script, args, verdict, post = st[:4]
        if args is None:                                  # a record-only check: no script is run
            print(f'=== {script}', flush=True)
            for label, c in post(''):
                print(f'  [{"ok" if c else "FAIL"}] {label}', flush=True)
                if not c:
                    bad.append(label)
            continue
        env = dict(os.environ, **st[4]) if len(st) > 4 else None
        name = ' '.join([script] + args)
        print(f'=== {name}', flush=True)
        t0 = time.time()
        p = subprocess.run([sys.executable, os.path.join(HERE, script)] + args, cwd=HERE, capture_output=True, text=True, env=env)
        tail = (p.stdout.strip().split('\n') or [''])[-1]
        ok = p.returncode == 0 and (verdict is None or verdict in p.stdout)
        print(f'  [{"ok" if ok else "FAIL"}] exit {p.returncode}; last line: {tail[:160]}  ({time.time() - t0:.0f} s)', flush=True)
        if not ok:
            print(p.stderr[-2000:])
            bad.append(name)
            continue
        for label, c in (post(p.stdout) if post else []):
            print(f'  [{"ok" if c else "FAIL"}] {label}', flush=True)
            if not c:
                bad.append(label)
    print(f'total {time.time() - t_all:.0f} s')
    print('ALL OK' if not bad else f'FAILED: {bad}')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
