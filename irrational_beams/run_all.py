"""Run every script of this directory in order, and check each one's verdict line and recorded output against the figures the papers
print; exit nonzero if anything fails. The directory serves two papers:

  the Theorem A note, "Irrational right triangles with finitely many perpendicular beams": the certified census (Section 5, Table 2,
      Appendix B; the counts of Section 1), Table 1, Remark 4.5(b), the second search of Section 5, the computations of Open problems
      1, 2 and 4 (Section 6) and Figures 1-5; and *checks* of steps of its hand proofs (Lemma 4.2, Lemma 4.4 with Theorem A(ST),
      Proposition 4.6 at m = 3), which are not part of those proofs;
  the correspondence paper (in preparation), "Finite perpendicular-beam partitions in large panels and the finite points of the
      limit map": Theorem 4.2 at small denominators and Example 4.6 (Appendix A), the counts of Section 7, the effective thresholds of
      Proposition 4.3 and Remark 4.4 (Appendices A and B), and Figure 1.

  python run_all.py            (about 45 minutes on two cores) the census re-certified on a sample (the record's 5 uncertified points,
                               the 8 rational ones, every 60th other point) and its figures read from data/census_exact_all.json (the
                               exact census record, written by the --full run); one gluing re-analysed at a sample of 20 census
                               points and at the two s976 points, its tally read from the research records; the unit census read
                               from its research record and its 12 finite points certified; M_eff on a sample of 19
  python run_all.py --full     every one of the 804 census points re-certified from scratch, one gluing at every census point and
                               every named point, and M_eff at all 59 points (about nine hours: the census about 3.5 h on two cores, one
                               gluing about 4.5 h on one, M_eff about 40 min)
  python run_all.py --sweep    also re-run both searches first: the census sweep (x in [0.1, 0.9], dx = 2.5e-5, N = 5000; about an hour
                               more), whose points are then certified instead of the record's, and the second search of Section 5
                               (the coincidence censuses at K = 20 and the hardened certificates of their finite points; hours more),
                               and the unit census of Open problem 2 (unit_census.py 3 6 2), whose 12 finite points are then certified

Everything else runs in full in every mode. The census points' numerical thresholds (Remark 4.4) are read from the research record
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
        return [(f'Remark 4.4 ({name}): M_eff at {len(R)} non-degenerate points -- {src["fam"]} named families (ten of the twelve of '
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
        return [(f'Remark 4.4, numerical thresholds ({rec_fam}, {rec_cen}): {len(Ff)} families (panels m <= 400 and 600, 1000, 3000, '
                 f'10000), {len(C)} census points (m <= 150 and 300, 1000, 3000); control ST2 = Theorem A(ST) j = 2: threshold {st2["M_true"]} '
                 f'(proved: 3); control: e moved off the gluing root fails at every point, at the panels where it is tested (m = 50, 400, 3000; census m = 40, 1000)',
                 len(Ff) == 10 and len(C) == 49 and st2['M_true'] == 3 and cen_panels
                 and not any(any(r['perturbed_pass']) for r in Ff + C))]
    return f


def chk_predict(name):
    def f(out):
        R = load(name)
        d = [r['M_pred'] - r['M_true'] for r in R]
        return [(f'Remark 4.4, second-order prediction ({name}): at the {len(R)} census points M_pred = threshold at {d.count(0)}, off by '
                 f'one at {sum(1 for x in d if abs(x) == 1)}, worse at {sum(1 for x in d if abs(x) > 1)} (paper: to within one panel)',
                 len(R) == 49 and all(abs(x) <= 1 for x in d))]
    return f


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
         ('lift_threshold.py', [], 'CONTROL ST2 (paper A: every m >= 3): PASS',
          chk_thresholds('lift_threshold.json', 'lift_threshold_census.json')),
         ('threshold_predict.py', [], 'match', chk_predict('threshold_predict.json'))]
    if full:
        C.append(('effective_M.py', [], 'sound 59 / 59 ; bound respected 59 / 59 ; e2 matches 10 of 10', chk_effective('effective_M.json')))
    else:
        C.append(('effective_M_sample.py', [], 'ALL OK', chk_effective('effective_M_record.json')))
    C.append(('figures.py', [], 'ALL OK', None))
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
