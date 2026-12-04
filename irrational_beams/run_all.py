"""Run every script of this directory (paper A: finite perpendicular-beam partitions at irrational angles) in order, and check each
one's verdict line and recorded output against the figures the paper prints; exit nonzero if anything fails.

  python run_all.py            (about 25 minutes) the census re-certified on a sample (the record's 5 uncertified points, the 8 rational ones, every 60th
                               other point), the rest of its figures read from data/census_record.json
  python run_all.py --full     every one of the 804 census points re-certified from scratch (about four hours on two cores)
  python run_all.py --sweep    also re-run the census sweep itself first (x in [0.1, 0.9], dx = 2.5e-5, N = 5000; about an hour more),
                               and certify ITS points instead of the record's

Theorem 6.2 at small denominators, the counts of Section 9, the numerical thresholds of the named families (lift_threshold.py) and
their second-order prediction (threshold_predict.py) run in full in every mode; the census points' numerical thresholds are read
from the research record data/lift_threshold_census.json (their selection needs research code not in the deposit). The effective
thresholds M_eff (Proposition 6.3, Remark 6.4): the default run recomputes them at a sample of 19 of the 59 points
(effective_M_sample.py, against the research record data/effective_M_record.json) and checks the paper's figures over all 59 on
that record; --full recomputes all 59 (effective_M.py, about half an hour) and checks the same figures on data/effective_M.json.

The scripts are the research keepers, copied (see README.md); each writes its record to data/ and the figures to figs/.
"""
import json
import os
import subprocess
import sys
import time
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, 'data')


def load(name):
    with open(os.path.join(D, name)) as f:
        return json.load(f)


def grab(out, after, upto):
    """The float printed right after the substring `after` (up to the next `upto`)."""
    i = out.index(after) + len(after)
    return float(out[i:].split(upto)[0].strip())


def chk_firr_even(out):
    return [('Lemma 4.1, even J: 201 admissible patterns, 191 with a constant <= 120, 10 linear in m', '201 structures: 191' in out),
            ('even J: the only vanishing linear form is 4(m - 2) at m = 2', 'vanishing only 4(m−2) at m = 2' in out),
            ('even J: 319 rationals p\'/Q, Q <= 120, excluded, min |E| > 2.5e-5', '319 rationals' in out and grab(out, 'min |E| ≥', '(') > 2.5e-5)]


def chk_firr_odd(out):
    return [('Lemma 4.1, odd J: 201 patterns; linear forms 2(m-1), 4(m-2), 4(m-1), 4m', '201 structures' in out
             and '[(2, -2), (4, -8), (4, -4), (4, 0)]' in out and 'vanishes at m = [2]' in out),
            ('odd J >= 3: 254 rationals excluded, min |E| > 1.7e-4', '254 rationals' in out and grab(out, 'min |E| ≥', '(') > 1.7e-4)]


PAPER = {'n2_4': dict(found=193, certified=193, rational=['2/3', '2/5', '4/5'], distinct_angles=192, uncertified=[]),
         'n6': dict(found=611, certified=609, rational=['2/7', '4/7', '6/7', '8/15'], uncertified=[0.2446654957, 0.6729409541])}


def chk_census(mode):
    def f(out):
        S = load(f'census_summary_{mode}.json')
        res = [(f'{S["recertified"]} points re-certified from scratch, every one agreeing with the record', S['disagreements'] == 0)]
        for k, want in PAPER.items():
            got = S[k]
            row = 'n = 2 and 4' if k == 'n2_4' else 'n = 6'
            res.append((f'Section 9 table, {row}: found {got["found"]}, certified {got["certified"]}, rational x = {", ".join(got["rational"])}',
                        all(got[a] == b for a, b in want.items() if a in ('found', 'certified', 'rational'))))
            res.append((f'{row}: irrational points all units, every branch count even, uncertified {got["uncertified"]}',
                        got['irrational_all_units'] and got['all_even'] and got['uncertified'] == want['uncertified']))
        res.append(('first row: 192 distinct angles (x = 2/5 found by two coincidences)', S['n2_4']['distinct_angles'] == 192))
        res.append((f'minimal polynomials of sigma of degrees {min(S["n2_4"]["deg_min"], S["n6"]["deg_min"])} to '
                    f'{max(S["n2_4"]["deg_max"], S["n6"]["deg_max"])} (paper: 1 to 33)',
                    min(S['n2_4']['deg_min'], S['n6']['deg_min']) == 1 and max(S['n2_4']['deg_max'], S['n6']['deg_max']) == 33))
        return res
    return f


def chk_shapes(out):
    d = load('shapes.json')
    return [('Section 9: of the 192 certified angles with n <= 4, 6 single fans, 184 = (m, m) + one palindromic fan, 2 resolved in part',
             d['angles'] == 192 and d['counts'] == {'single': 6, 'resolved': 184, 'partial': 2})]


def chk_effective(name):
    def f(out):
        R = load(name)
        src = Counter(r['src'] for r in R)
        nK = sum(v for k, v in src.items() if k.startswith('K'))
        ratios = [r['ratio'] for r in R if r['ratio'] is not None]
        e2 = [r['e2_matches_s979'] for r in R if r['src'] == 'fam']
        m38 = sorted({r['M_eff'] for r in R if r['name'] in ('ST2', '3/8')})
        cls = [r for r in R if r['src'].startswith('K')]
        return [(f'Remark 6.4 ({name}): M_eff at {len(R)} non-degenerate points -- {src["fam"]} named families (ten of the twelve of '
                 f'Appendix B), {src["s990"]} points of (1/6, 1/4), {nK} class points at K = -1..2 (paper: 59 = 10 + 25 + 24)',
                 len(R) == 59 and src['fam'] == 10 and src['s990'] == 25 and nK == 24
                 and sorted(k for k in src if k.startswith('K')) == ['K-1', 'K0', 'K1', 'K2']),
                (f'every M_eff >= the numerical threshold ({sum(r["sound"] for r in R)}/59); the control -- remainder bounds against the '
                 f'exact values at 50 digits, panels M_eff, M_eff + 4, ..., M_eff + 40 and m = 1000 -- never exceeded (worst ratio '
                 f'{max(r["bound_worst_ratio"] for r in R):.8f} <= 1); e_2 equal to lift_check.py\'s at {sum(1 for x in e2 if x)}/10 families',
                 all(r['sound'] for r in R) and all(r['bound_worst_ratio'] <= 1 for r in R) and e2 == [True] * 10),
                (f'M_eff / numerical threshold from {min(ratios):.2f} to {max(ratios):.2f} (paper: between 1.6 and 7.5); M_eff at 3/8 = '
                 f'{m38} (paper: 5)', f'{min(ratios):.1f}' == '1.6' and f'{max(ratios):.1f}' == '7.5' and m38 == [5]),
                (f'on the class: numerical threshold = 1 - min delta at {sum(r["M_true"] == r["mmin"] for r in cls)}/{len(cls)} points '
                 '(paper: at every point tested)', len(cls) == 24 and all(r['M_true'] == r['mmin'] for r in cls))]
    return f


def chk_thresholds(rec_fam, rec_cen):
    def f(out):
        F, C = load(rec_fam), [r for r in load(rec_cen) if 'skipped' not in r]
        Ff = [r for r in F if 'M_true' in r]
        st2 = next(r for r in Ff if r['name'] == 'ST2')
        cen_panels = all(r['m_first'] <= 150 for r in C)
        return [(f'numerical thresholds ({rec_fam}, {rec_cen}): {len(Ff)} families (panels m <= 400 and 600, 1000, 3000, 10000), '
                 f'{len(C)} census points (m <= 150 and 300, 1000, 3000); control ST2 = Theorem A(ST) j = 2: threshold {st2["M_true"]} '
                 f'(proved: 3); control: e moved off the gluing root fails at every point, at the panels where it is tested (m = 50, 400, 3000; census m = 40, 1000)',
                 len(Ff) == 10 and len(C) == 49 and st2['M_true'] == 3 and cen_panels
                 and not any(any(r['perturbed_pass']) for r in Ff + C))]
    return f


def chk_predict(name):
    def f(out):
        R = load(name)
        d = [r['M_pred'] - r['M_true'] for r in R]
        return [(f'second-order prediction ({name}): at the {len(R)} census points M_pred = threshold at {d.count(0)}, off by one at '
                 f'{sum(1 for x in d if abs(x) == 1)}, worse at {sum(1 for x in d if abs(x) > 1)} (paper: to within one panel)',
                 len(R) == 49 and all(abs(x) <= 1 for x in d))]
    return f


def chk_lines(out):
    """the check lines a script prints itself ('  [ok] ...'), echoed into run_all's output."""
    return [(line.split('] ', 1)[1], line.startswith('  [ok]')) for line in out.split('\n') if line.startswith('  [ok]') or line.startswith('  [FAIL]')]


def steps(full, sweep):
    mode = 'all' if (full or sweep) else 'sample'
    S = [('firr_J_even.py', [], None, chk_firr_even),
         ('firr_J_odd.py', [], None, chk_firr_odd),
         ('st_count.py', [], 'C5 (control fires): HOLD', None),
         ('prop_w_m3.py', [], 'ALL OK', None)]
    if sweep:
        for lo in ('0.1', '0.2', '0.3', '0.4', '0.5', '0.6', '0.7', '0.8'):
            hi = str(round(float(lo) + 0.1, 1))
            S.append(('census_sweep.py', ['sweep', lo, hi, '0.000025', '5000', '2'], None, None))
            S.append(('census_retest.py', [f'data/s977_connection_census_{lo}_{hi}.json'], 'finite (C0.test)', None))
    S.append(('census_exact.py', [mode] + (['--sweep'] if sweep else []), 'ALL OK', chk_census(mode)))
    if not sweep:
        S.append(('shapes.py', [mode], 'ALL OK', chk_shapes))
    S.append(('lift_check.py', [], 'ALL ASSERTIONS HOLD', None))
    S.append(('lift_twelve.py', [], 'ALL OK', chk_lines))
    S.append(('limit_census.py', ['60'], 'data/limit_census_Q60.json', None))
    S.append(('limit_points.py', [], 'ALL OK', chk_lines))
    S.append(('lift_threshold.py', [], 'CONTROL ST2 (paper A: every m >= 3): PASS',
              chk_thresholds('lift_threshold.json', 'lift_threshold_census.json')))
    S.append(('threshold_predict.py', [], 'match', chk_predict('threshold_predict.json')))
    if full:
        S.append(('effective_M.py', [], 'sound 59 / 59 ; bound respected 59 / 59 ; e2 matches 10 of 10', chk_effective('effective_M.json')))
    else:
        S.append(('effective_M_sample.py', [], 'ALL OK', chk_effective('effective_M_record.json')))
    S.append(('figures.py', [], 'ALL OK', None))
    return S


def main():
    full, sweep = '--full' in sys.argv, '--sweep' in sys.argv
    bad = []
    for script, args, verdict, post in steps(full, sweep):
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
        for label, c in (post(p.stdout) if post else []):
            print(f'  [{"ok" if c else "FAIL"}] {label}', flush=True)
            if not c:
                bad.append(label)
    print('ALL OK' if not bad else f'FAILED: {bad}')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
