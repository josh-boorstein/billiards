"""Run every script of this directory (paper: non-periodic perpendicular billiards in rational polygons of every odd denominator
N >= 15) in order, then check each one's record against the figures the paper prints (Table A.3, rows 1-12, and Appendix A.1);
exit nonzero if anything fails.

  python run_all.py              about one and three-quarter hours on one core
  python run_all.py --quick      skip the long steps and the checks that read their output (about 20 minutes; the catalogue is
                                 then the shipped research record)
  python run_all.py --check      only the checks, on the records already in data/

The scripts are the research keepers, copied (see README.md); each writes its record to data/ and the figures to figs/.
The catalogue of non-periodic triangle classes (input of row 6) is recomputed from scratch (28 triangles, six directions each,
about 20 minutes) and compared with the research record, shipped as data/s626_noncp_catalogue_shipped.json.
"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.environ.get('RUN_ALL_DATA', os.path.join(HERE, 'data'))
CAT = os.path.join(D, 's626_noncp_catalogue.json')
SHIPPED = os.path.join(D, 's626_noncp_catalogue_shipped.json')   # the research record, for comparison

# (script, arguments, about how many minutes, long?)   long steps and their readers are skipped by --quick
STEPS = [
    ('row01_ear_exact.py', [], 2, False),
    ('row02_rhombus.py', [], 1, False),
    ('row02_witnesses.py', [], 3, False),
    ('row03_para_sweep.py', [], 2, False),
    ('row03_para_rotation.py', [], 1, False),
    ('row04_ear_cp.py', [], 3, False),
    ('row05_onset.py', [], 4, False),
    ('noncp_catalogue.py', [], 20, True),
    ('row06_kites.py', ['--trace'], 15, True),
    ('row07_census.py', ['15'], 3, False),
    ('row07_five.py', [], 1, False),
] + [('row08_walls.py', [t], 2, False) for t in
     ['5:1,2,3,4', '1256', '1346', '9:1,2,7,8', '9:1,3,6,8', '9:1,4,5,8', '11:1,2,9,10', '11:1,3,8,10', '11:1,4,7,10',
      '11:1,5,6,10', '13:1,2,11,12', '13:1,3,10,12', '13:1,4,9,12', '13:1,5,8,12', '13:1,6,7,12',
      '5:1,1,4,4', '7:1,1,6,6', '9:1,1,8,8', '11:1,1,10,10']] + [
    ('row09_isosceles.py', ['7:1,1,6,6', '5:1,1,4,4', '9:1,1,8,8'], 3, False),
    ('row10_free_scan.py', ['d', '120'], 12, True),
    ('row11_twist_survey.py', ['20000'], 30, True),
    ('row12_apex_census.py', ['9', '51'], 12, True),
    ('figures.py', ['2', '3'], 1, False),
    ('fig_ear.py', [], 1, False),
    ('fig_schematics.py', [], 1, False),
    ('fig_slots.py', [], 1, False),
    ('fig_transfer.py', [], 1, False),
    ('fig_visits.py', [], 1, False),
]


def prepare_catalogue():
    """Start the catalogue empty, so noncp_catalogue.py recomputes every row; the research record stays as SHIPPED."""
    if os.path.exists(CAT):
        os.remove(CAT)


def run_steps(quick):
    log = []
    if quick and not os.path.exists(CAT):            # --quick skips the catalogue step: read the research record instead
        import shutil
        shutil.copy(SHIPPED, CAT)
    for script, args, minutes, long_ in STEPS:
        if quick and long_:
            print(f'--- skip {script} {" ".join(args)} (long)', flush=True)
            continue
        if script == 'noncp_catalogue.py':
            prepare_catalogue()
        t = time.time()
        print(f'--- {script} {" ".join(args)} (about {minutes} min)', flush=True)
        os.makedirs(os.path.join(D, 'logs'), exist_ok=True)
        tag = '_'.join([script[:-3]] + [a.replace(':', '_').replace(',', '') for a in args[:1]])
        with open(os.path.join(D, 'logs', tag + '.txt'), 'w') as lf:
            r = subprocess.run([sys.executable, script] + args, cwd=HERE, stdout=lf, stderr=subprocess.STDOUT)
        log.append({'script': script, 'args': args, 'rc': r.returncode, 'secs': round(time.time() - t)})
        print(f'    exit {r.returncode}, {log[-1]["secs"]} s', flush=True)
        json.dump(log, open(os.path.join(D, 'run_all_log.json'), 'w'), indent=1)
    return log


def load(name):
    with open(os.path.join(D, name)) as f:
        return json.load(f)


def log_text(tag):
    p = os.path.join(D, 'logs', tag + '.txt')
    return open(p).read() if os.path.exists(p) else ''


def f0(x):
    return float(x[0] if isinstance(x, list) else x)


def chk_ear_exact():
    t = log_text('row01_ear_exact')
    return [('Appendix A.1, row 1: the exact one-variable check of the proof of Theorem 5.1 (126 conditions: 16 vanish, 110 positive)',
             'ALL_OK' in t)]


def chk_rhombus():
    t = log_text('row02_rhombus')
    return [('Row 2: the rhombus (3,2,3,2)/5 — the script ran and printed the exact free fraction phi/5', 'φ/5' in t or 'phi/5' in t)]


def chk_witnesses():
    w = load('s929_asym_witness.json')
    ok = [round(float(r['t_star']), 12) for r in w] == [0.095459452979, 0.540706695280] and all(f0(r['one_minus_R']) > 0.01 for r in w)
    mc = all(abs(f0(r['one_minus_R']) - r['mc']['share']) < 3 * r['mc']['sigma'] for r in w)
    return [('Row 2: free cylinders of (2,4,5,7)/9 at t* = 0.0954594529790…, (4,5,9,12)/15 at t* = 0.5407066952799…', ok),
            ('Row 2: the area agrees with the independent Monte Carlo estimate (within 3 sigma)', mc)]


def chk_para():
    f = load('s1079_para_field.json')
    ex = {(r['p'], r['q']): r for r in f['exact'] if r['N'] == 7 and r['a'] == [5, 2, 5, 2] and 'p' in r}
    p30 = [r for (p, q), r in ex.items() if p <= 30 and q <= 30]
    law = all((r['nfree'] > 0) == (abs(r['p'] - r['q']) <= 3) for r in p30)
    two = all(r['nfree'] == 4 for r in p30 if abs(r['p'] - r['q']) <= 3)       # two free cylinders in each of the two directions
    irr = [r for r in f['exact'] if 'name' in r]
    ar = [r for r in f['area_test'] if r['group'] in ('K', 'C')]
    rot = load('s1079_para_rotation.json')
    return [('Row 3: (5,2,5,2)/7, all 555 ratios p/q in lowest terms with p, q <= 30: free cylinders exactly when |p - q| <= 3, '
             'two of them; completely periodic on every row', len(p30) == 555 and law and two and all(r['cp'] for r in p30)),
            ('Row 3: no free cylinder at 2cos(2pi/7), 1 + 2cos(4pi/7) and their sum (exact), nor at the 23 irrational ratios of the '
             'area test', len(irr) == 3 and all(r['nfree'] == 0 for r in irr) and len(ar) == 23 and all(abs(r['one_minus_R']) < 1e-20 for r in ar)),
            ('Row 3, Proposition 4.3: transversal fraction 1 - |p - q|/delta on every free row; the area closed form on the 46 rationals',
             rot['exact_wrong'] == [] and rot['mass_ratio_max_err'] < 1e-8 and float(rot['area_rows_max_err']) < 1e-25)]


def chk_ear_cp():
    e = load('s1078_ear_cp.json')
    rows = [r for r in e['rows'] if 'skip' not in r]
    a1 = [r for r in rows if r['a'] == 1]
    return [('Row 4: 54 ears, each completely periodic (cylinders only)', e['n_ears'] == 54 and not e['fail']
             and all(set(r['ear_counts']) == {'cylinder'} for r in rows)),
            ('Row 4: S1(m; pi/N) at the 43 with a = 1 has components with no periodic orbit',
             len(a1) == 43 and all(r['quad_counts'].get('no_periodic', 0) > 0 for r in a1))]


def chk_onset():
    v = load('s954_onset_converse.json')['verdict']
    return [('Row 5, Problem 2: below the edge every S1(m; a pi/N) computed is completely periodic (188 rows); at the first admissible '
             'N > 14ma (12 pairs) none is', v['rows'] == 188 and v['nonCP_below'] == [] and v['C_holds'] and v['ctrl_fires'])]


def chk_catalogue():
    old, new = load('s626_noncp_catalogue_shipped.json'), load('s626_noncp_catalogue.json')
    same = sorted(old) == sorted(new) and all(
        [(x['dir'], x['counts']) for x in new[k]['dirs']] == [(x['dir'], x['counts']) for x in old[k]['dirs']] for k in old)
    return [('Row 6 input: the 28 catalogued triangles re-certified in all six directions; every decomposition equals the research record',
             same)]


def chk_kite127():
    s = load('s929_kite_noncp.json')['selection']
    got = {(tuple(x['kite']), x['N']): x['counts'] for x in s}
    c = got.get(((119, 45, 45, 45), 127), {})
    return [('Row 6, Remark 5.6: the kite (119,45,45,45)/127 has cylinders and 4 components with no periodic orbit',
             c.get('no_periodic') == 4 and c.get('cylinder', 0) > 0)]


def chk_trap():
    c = [r for r in load('s932_transfer_census.json') if r['a'][0] <= r['a'][1] and 2 * r['a'][1] < r['N'] <= 15]
    acyc = [r for r in c if not r['cyclic']]
    five = load('s932_five_acyclic.json')
    out = [('Row 7, Remark 6.9: 78 angle vectors, 32 acyclic', (len(c), len(acyc)) == (78, 32)),
           ('Row 7, Remark 6.9: (H1), (H3) for the five with a0 >= 2 (846, 3102, 3078, 230, 1760 wall families)',
            five['all_ok'] and [r['fams'] for r in five['rows']] == [846, 3102, 3078, 230, 1760])]
    tags = ['5_1234', '1256', '1346', '9_1278', '9_1368', '9_1458', '11_12910', '11_13810', '11_14710', '11_15610', '13_121112',
            '13_131012', '13_14912', '13_15812', '13_16712']
    ok = True
    for t in tags:
        w = load(f's931_twist_walls_{t}.json')
        ok &= not w['fail'] and all(d['reverse_ends'] for d in w['infinite']) and w['pair_stats']['finite_coincidences'] == 0
    iso = [load(f's931_twist_walls_{t}.json') for t in ('5_1144', '7_1166', '9_1188', '11_111010')]
    out += [('Row 8, Remark 6.10(a): for the 15 vectors with a0 = 1, N <= 13, two wall families meet only when one is the reverse '
             'of the other', ok),
            ('Row 9, Remark 6.10(b): the isosceles controls — the computation detects meetings that are not reversals',
             all(not all(d['reverse_ends'] for d in w['infinite']) for w in iso))]
    return out


def chk_free_scan():
    d = [r for r in load('s930_free_scan_d.json') if r['a'] == [2, 7, 8, 13]][0]
    free = sorted({round(float(x['t']), 6) for x in d['flagged'] if x['one_minus_R'] > 1e-6})
    return [('Row 10: (2,7,8,13)/15 — free cylinders at the two shapes found, t* = 0.054035, 0.071777', free == [0.054035, 0.071777])]


def chk_twist():
    d = load('s931_twist_survey.json')
    cyc = ['[2, 3, 8, 9]/11', '[2, 5, 6, 9]/11', '[3, 4, 7, 8]/11', '[3, 5, 8, 10]/13', '[2, 7, 8, 13]/15']
    tail = [k for k in cyc if d[k]['frac_capped']['100000'] > 0]
    return [('Row 11, Problem 1: five cyclic families, 20000 samples each; the capped fraction falls like 1/cap on the two with a '
             'measurable tail, (3,4,7,8)/11 and (3,5,8,10)/13', all(d[k]['nsamp'] == 20000 for k in cyc)
             and tail == ['[3, 4, 7, 8]/11', '[3, 5, 8, 10]/13']
             and all(5 <= d[k]['frac_capped'][c] * int(c) <= 25 for k in tail for c in ('2000', '20000', '100000')))]


def chk_apex():
    d = load('s946_apex_census.json')
    S2 = lambda m, N: [N - 2 * m - 2, 4 * m, N - 2 * m, 2]
    ok = True
    for m, onset in ((2, 31), (3, 47)):
        for N in range(9, 52, 2):
            if N - 2 * m - 2 > 0 and 4 * m < N:
                has = S2(m, N) in [r['angles'] for r in d[str(N)]['nonCP_rows']]
                ok &= has == (N >= onset)
    return [('Row 12, Problem 4: S2(m) has components with no periodic orbit exactly for N >= 16m - 1, m = 2, 3, odd N <= 51', ok)]


def chk_figs():
    names = ['fig2', 'fig3', 'fig_ear', 'fig_thmA', 'fig_cut', 'fig_omega', 'fig_slots', 'fig_transfer', 'fig_visits']
    return [('Figures written: ' + ', '.join(names), all(os.path.exists(os.path.join(HERE, 'figs', n + '.pdf')) for n in names))]


def chk_steps():
    p = os.path.join(D, 'run_all_log.json')
    if not os.path.exists(p):
        return []
    log = load('run_all_log.json')
    return [(f'every script ran without error ({len(log)} steps; the isosceles control asserts its result)',
             all(x['rc'] == 0 for x in log))]


CHECKS = [(chk_ear_exact, False), (chk_rhombus, False), (chk_witnesses, False), (chk_para, False), (chk_ear_cp, False),
          (chk_onset, False), (chk_catalogue, True), (chk_kite127, True), (chk_trap, False), (chk_free_scan, True), (chk_twist, True),
          (chk_apex, True), (chk_figs, False), (chk_steps, False)]


def checks(quick):
    """(statement, passed) pairs: each script's verdict line and recorded output against the paper's figures."""
    res = []
    for f, long_ in CHECKS:
        if quick and long_:
            continue
        try:
            res += f()
        except Exception as ex:          # a missing or malformed record is a failure, not a crash
            res.append((f'{f.__name__}: {type(ex).__name__}: {ex}', False))
    return res


def main():
    quick = '--quick' in sys.argv
    if '--check' not in sys.argv:
        log = run_steps(quick)
        bad = [x for x in log if x['rc'] != 0]
        for x in bad:
            print('FAILED', x['script'], ' '.join(x['args']), 'exit', x['rc'])
    else:
        bad = []
    res = checks(quick)
    for s, ok in res:
        print('OK  ' if ok else 'FAIL', s)
    n_ok = sum(ok for _, ok in res)
    print(f'{n_ok}/{len(res)} checks pass; {len(bad)} step(s) failed')
    sys.exit(0 if not bad and n_ok == len(res) else 1)


if __name__ == '__main__':
    main()
