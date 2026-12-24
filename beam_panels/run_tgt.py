"""Run the scripts of the paper TGT and check each one's output against what the paper prints; exit nonzero if anything fails.

  TGT  Perpendicular beams in right triangles: above G = 1/4, every staying cell of the limit map has a closed-form region in each
       panel, non-empty exactly from a threshold panel on

  python run_tgt.py          every script of run time up to a few minutes is re-run (about 15 minutes on one core); the three long
                             ones (s1137_pair_gen.py ~27 min, s1142_lift_k.py ~35 min, s1129_tree_threshold.py ~40 min) are checked
                             against their shipped records in data/ -- those check lines say "record"
  python run_tgt.py --full   re-runs the three long ones too (about 1 h 40 min more), then checks the records they write (the
                             shipped records are first renamed data/<name>.shipped.json: s1137_pair_gen.py resumes past the
                             rows already in its record)

TGT's proofs use no computation. The scripts are the research keepers, copied under their research names (see README.md and
MANIFEST.md); each writes its record to data/ or its figure to figs/ (fig_*.pdf, the names of the paper's source). Every check line
names the statement it reproduces, with the statement numbers of the current version, and the figures the paper prints.
"""
import json
import math
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
FULL = '--full' in sys.argv


def num(pattern, out, k=1):
    m = re.search(pattern, out)
    if not m:
        raise ValueError(f'no match for {pattern!r}')
    return m.group(k)


def rec(name):
    return json.load(open(os.path.join(HERE, 'data', name)))


def fig(stem):
    return os.path.exists(os.path.join(HERE, 'figs', f'fig_{stem}.pdf'))


def r5(x):
    return f'{x:.5f}'


def r6(x):
    return f'{x:.6f}'


# ------------------------------------------------------------------------------------------------ figures
def chk_unfold(out):
    return [('TGT, Figure 1 (fig:unfold, also CNT\'s): m = 3, e = 1.4, height s = 0.62, labels e and 2; Lemma 2.1 on 20000 random hits; '
             'control (shifted windows) fires', 'Lemma lem:window holds on 20000 random hits' in out and 'CONTROL (3) fires' in out
             and 'labels [1.4, 2.0, 1.4] moments [0.62,' in out and fig('unfold'))]


def chk_stair(out):
    lv = eval(num(r'levels (\[.*\])', out))
    g4 = [g for h, g, f in lv if h == 4]
    f3 = [f for h, g, f in lv if h == 3]
    return [(f'TGT, Figure 2 (fig:stair): m = 8, e = 1.4, the cap H_c = 3 has g_4 = 0 ({g4}) and f_3 > 0 ({f3})',
             g4 == [0.0] and f3 and f3[0] > 0 and fig('stair'))]


def chk_atlas(out):
    return [('TGT, Figure 3 (fig:atlas): the staying atlas cells with |W| <= 4 and the partner cells |p| <= 3 = predicted; control '
             '(parity reversed) fires', 'CONTROL (1):' in out and 'CONTROL (2) fires' in out and 'CONTROL (3): J(C_inf(empty)) = F' in out
             and fig('atlas'))]


def chk_rstep(out):
    nb = int(num(r'CONTROL \(3\) fires: psi without \+ g_h fails on (\d+)/4000', out))
    return [(f'TGT, Figure 4 (fig:rstep): m = 8, e = 1.1, levels 0-2; first return = conjugate of the source exchange on 4000 points; '
             f'control fires ({nb}/4000)', 'CONTROL (1): gamma valid' in out and 'CONTROL (2): first return' in out and nb > 0
             and fig('rstep'))]


def chk_regions(out):
    rows = {(w, int(m)): float(ov) for w, m, ov in re.findall(r'(\w+)\s+m=\s*(\d+) window .* overlap ([+-][\d.e+-]+)', out)}
    want = [('RT', 6), ('RT', 10), ('RT', 40), ('RSRS', 6), ('RSRS', 10), ('RSRS', 15), ('RSRS', 40)]
    ok = all(k in rows for k in want) and all(rows[('RT', m)] > 0 for m in (6, 10, 40)) and rows[('RSRS', 15)] < 0 \
        and rows[('RSRS', 6)] < 0 and rows[('RSRS', 40)] > 0
    return [('TGT, Figure 5 (fig:regions): RT at m = 6, 10, 40 meets the limit window, RSRS at m = 6, 10, 15 wholly off it, at 40 not',
             ok and fig('regions')),
            ('TGT, Section 11: the closed form drawn in Figure 5 matches propagation to 1e-8 at the midpoint of each window (asserted '
             'in the script for every window drawn)', ok)]


def chk_chain(out):
    L = {t: re.search(rf'{t}\s+e=([\d.]+)\s+chain (\[.*?\])\s+lower end ([\d.]+)\s+other cells (\d+)', out) for t in ('below', 'root', 'above')}
    em = float(L['root'].group(1))
    ok = (all(L.values()) and r5(em) == '0.85465' and abs(float(L['below'].group(1)) - (em - 0.0005)) < 1e-6
          and abs(float(L['above'].group(1)) - (em + 0.001)) < 1e-6 and int(L['below'].group(4)) == 14 and int(L['root'].group(4)) == 0
          and int(L['above'].group(4)) == 9)
    return [(f'TGT, Figure 6 (fig:chain): xi = [1; 5, 2, 4], w = RRTTR, m = 11, e_m = {r5(em)}; at e_m - 0.0005, e_m, e_m + 0.001 '
             f'the chain cells with {L["below"].group(4)}, {L["root"].group(4)}, {L["above"].group(4)} other cells (printed 0.85465; '
             f'14 and 9)', ok and fig('chain'))]


def chk_spine(out):
    return [('TGT, Figure 7 (fig:spine) and Example 10.1: kappa_0 = 1.61634, lambda = 1.97339, rho^(1) = 2.80072, rho^(1) - lambda = '
             '0.82734, 1/rho_2 = 0.68183, rho_3 = 1.29156 (asserted to 5e-6 in the script); the spine is R',
             'CONTROLS: Example A digits reproduced; spine = R' in out and fig('spine'))]


# ------------------------------------------------------------------------------------------------ Sections 1-9
def chk_capleak(out):
    d = rec('s1173_cap_leak.json'); L, C = d['leak'], d['control']
    ok = (L['m'] == 3 and L['e'] == 1.2 and sorted([L['a'], L['b']]) == [-0.1, 0.0] and 3.9 in L['labels']
          and abs(L['half_N'] - 3.6) < 1e-12 and 3.9 > L['m'] + L['e'] / 2)
    return [(f'TGT, Remark 3.5: m = 3, e = 1.2, gates 0 and -0.1: a launch meets a window of label 3.9 > m + e/2 = 3.6 (labels '
             f'{L["labels"]}, word {L["word"]})', ok),
            (f'TGT, Remark 3.5 (control, Proposition 3.4): the generated pairs at the same (m, e) leak on {C["leaking"]} of '
             f'{C["generated_pairs"]}', C['leaking'] == 0 and C['generated_pairs'] == 10)]


def chk_sliver(out):
    d = rec('s1170_sliver_witness.json'); R = {(r['word'], r['m']): r for r in d['rows']}
    a = R[('RS', 5)]['scan']; b = R[('RS', 30)]['scan']; L = b['e_hi'] - b['e_lo']
    grid_step = 0.5 / b['grid']                          # the scan's e-grid on (1/2, 1)
    alive = all(r['scan']['w_max'] > 0 for r in d['rows'])
    panels = all(sorted(m for (w, m) in R if w == W) == sorted({2 * h + 3, 2 * h + 4, 2 * h + 8, 30})
                 for W, h in (('RS', 1), ('RSR', 2), ('RRS', 2), ('TTS', 2)))
    prop = all(r.get('census_end_err') is not None and r['census_end_err'] < 1e-8 for r in d['rows'] if r['m'] <= 2 * r['H'] + 8)
    return [(f'TGT, the paragraph after Theorem 6.4: p = RS at m = 5 non-empty for e in ({a["e_lo"]:.4f}, {a["e_hi"]:.4f}), width up to '
             f'{a["w_max"]:.3f} (printed (0.7872, 0.7968), 0.024)', (f'{a["e_lo"]:.4f}', f'{a["e_hi"]:.4f}') == ('0.7872', '0.7968')
             and f'{a["w_max"]:.3f}' == '0.024'),
            (f'TGT, the paragraph after Theorem 6.4: at m = 30 an e-interval of length {L:.2e} on a grid of step {grid_step:.1e} (so in '
             f'[{L:.1e}, {L + 2 * grid_step:.2e}]) near {b["e_lo"]:.4f}, width up to {b["w_max"]:.1e} (printed about 1e-4, 0.7511, 4e-4)',
             L <= 1e-4 <= L + 2 * grid_step and abs(b['e_lo'] - 0.7511) < 1e-4 and abs(b['e_hi'] - 0.7511) < 1e-4
             and f'{b["w_max"]:.0e}' == '4e-04'),
            ('TGT, the paragraph after Theorem 6.4: RSR, RRS, TTS (and RS) non-empty at the panels 2H + 3, 2H + 4, 2H + 8 and 30',
             alive and panels),
            ('TGT, the paragraph after Theorem 6.4: at the panels up to 2H + 8 propagation finds the same cells (ends to 1e-8); control fires',
             prop and d['control_fires'] and d['all_items_met'])]


def chk_pairgen(out):
    d = rec('s1137_pair_gen.json'); tag = '' if FULL else ' (record)'
    sh = {m: [r['tree'] for r in d['rows'] if r['m'] == m] for m in (18, 40)}
    mean = {m: sum(v) / len(v) for m, v in sh.items()}
    mx = max(r['maxseg'] for r in d['rows'])
    return [(f'TGT, Remark 8.2 (i){tag}: averaged over {len(sh[18])} values of G, the cells all of whose segments are tree words cover '
             f'{mean[18]:.4f} of the leg at m = 18 and {mean[40]:.4f} at m = 40 (printed 0.9956, 0.9992)',
             (f'{mean[18]:.4f}', f'{mean[40]:.4f}') == ('0.9956', '0.9992')),
            (f'TGT, Example 10.1{tag}: the share of the other cells falls as m grows ({1 - mean[18]:.4f} -> {1 - mean[40]:.4f})',
             1 - mean[40] < 1 - mean[18]),
            (f'TGT, Remark 8.2 (ii){tag}: slow orbits have more than 10^4 segments (largest count read {mx}, reader capped at 2e4)',
             mx > 10 ** 4)]


def chk_climb(out):
    a = re.search(r'\(a\) (\d+) random T_G cells .*?, (\d+) leaving the first pair: G-slice ONE interval on (\d+)/(\d+) alive rows', out)
    dp = re.search(r'\(a\) deep stratum n >= 30: (\d+) cells, (\d+) leaving the first pair: ONE interval on (\d+)/(\d+)', out)
    b = re.search(r'\(b\) .*: (\d+)/(\d+) faces change sign more than once', out)
    c = re.search(r'\(c\) .*non-monotone in G on (\d+)/(\d+) faces, of which (\d+) change sign', out)
    ctrl = re.search(r'CONTROL union .*: (\d+) of (\d+) pairs give two runs \(fires\)', out)
    return [(f'TGT, Section 1 (2) and Remark 8.2 (iii): climbing cells, one window measured only -- the G-slice is one interval on '
             f'{a.group(3)}/{a.group(4)} alive rows ({a.group(1)} cells) and {dp.group(3)}/{dp.group(4)} (deep stratum) (ledger: 6709/6709, '
             f'1663/1663)', a.group(3) == a.group(4) == '6709' and dp.group(3) == dp.group(4) == '1663'),
            (f'TGT, Remark 8.2 (iii): faces can turn on the arc -- {c.group(1)}/{c.group(2)} scaled faces non-monotone (none changing sign), '
             f'{b.group(1)}/{b.group(2)} faces change sign twice (ledger: 666/193365, 0/281724)',
             (c.group(1), c.group(2), c.group(3), b.group(1), b.group(2)) == ('666', '193365', '0', '0', '281724')),
            (f'TGT, Section 1 (2): control (union of two cells\' slices -> two runs) fires on {ctrl.group(1)} of {ctrl.group(2)} pairs',
             ctrl is not None and int(ctrl.group(1)) > 0)]


def chk_liftk(out):
    d = rec('s1142_lift_k.json'); tag = '' if FULL else ' (record)'
    C = d['C']; fail = [r for r in C if r['M'] > r['m0']]
    ctrl = [r for r in C if r['K'] == -1]
    lo, hi = min(r['M_over_sqrtq'] for r in fail), max(r['M_over_sqrtq'] for r in fail)
    fam = sorted((r['q'], r['M']) for r in C if r['cf'][:2] == [5, 1] and set(r['cf'][2:]) == {2})
    return [(f'TGT, Section 1 (3){tag}: the first panel M carrying a class point\'s partition exceeds 2|w| + 1 on {len(fail)} of the '
             f'{len(C) - len(ctrl)} T-heavy rows at K >= 0, with M/sqrt q between {lo:.3f} and {hi:.3f} (along [5; 1, 2^k]: (q, M) = {fam}); '
             f'control K = -1 clean at m0', len(fail) >= 4 and hi / lo < 1.3 and all(r['M'] == r['m0'] for r in ctrl) and ctrl)]


def chk_zoom(out):
    s = num(r'(SUMMARY: .*)', out)
    nz, nc = int(num(r'SUMMARY: (\d+) zooms, (\d+) clean', s)), int(num(r'SUMMARY: (\d+) zooms, (\d+) clean', s, 2))
    return [(f'TGT, Section 1 (4): on {nz} zooms and {nc} clean cell ends no coarser panel m\' matches to o(alpha^2) (rho not one '
             f'constant in any zoom) (printed: five zooms, about fifteen ends)', nz == 5 and 12 <= nc <= 18 and s.endswith('True')),
            ('TGT, Section 1 (4): control -- at alpha = 0 the zoom commutes on the matched (S) images, and the image filter bites',
             re.search(r'CONTROL: .*: True', out) is not None)]


def chk_height(out):
    c = float(num(r'c = ([\d.]+)', out))
    closed = math.pi ** 2 / (21 * 1.2020569031595942)
    return [(f'TGT, Corollary 9.2: 2c = pi^2/(21 zeta(3)) = {closed:.5f} (printed 0.39098); the script\'s c = {c} (2c = {2 * c:.5f}), its '
             f'series checks pass', f'{closed:.5f}' == '0.39098' and f'{2 * c:.5f}' == '0.39098' and 'ALL OK' in out
             and '(C) partial sums approach the closed form from below with a 1/M tail: True' in out)]


def chk_partner(out):
    D = float(num(r'D = ([\d.]+) \(Richardson', out)); cs = float(num(r'c\* = ([\d.]+)', out))
    G, ex = float(num(r'CONTROL Σ_all = ([\d.]+) vs exact ([\d.]+)', out)), float(num(r'CONTROL Σ_all = ([\d.]+) vs exact ([\d.]+)', out, 2))
    return [(f'TGT, Corollary 9.2: Omega = {D:.10f}, 2c* = {2 * cs:.5f} (printed 0.2395952584, 0.26059)',
             f'{D:.10f}' == '0.2395952584' and f'{2 * cs:.5f}' == '0.26059'),
            (f'TGT, Remark 9.3 (i): the same solver with + returns sum_V (a_V + b_V)^-3 to {abs(G - ex):.1e} (printed 4e-14); all checks pass',
             f'{abs(G - ex):.0e}' == '4e-14' and 'ALL OK' in out)]


def chk_omega(out):
    s = num(r'(SUMMARY: .*)', out); d = float(num(r'agree on Omega to ([\d.e+-]+)', s))
    return [(f'TGT, Remark 9.3 (i): two independent implementations agree on Omega to {d:.1e} (printed 4e-14)', d < 4e-14),
            ('TGT, Remark 9.3 (i): control -- both solvers return Sigma_all to 4e-14', re.search(r'CONTROL: .*: True', out) is not None
             and 'ALL OK' in out)]


def chk_mesh(out):
    d = rec('s1149_mesh.json'); MR = ('25', '50', '100', '200', '400')
    vals = [d[W]['rate'][m]['m2'] for W in d for m in MR]
    lev = max(abs(d[W]['rate']['400']['m2'] / d[W]['rate']['200']['m2'] - 1) for W in d)
    H = sorted({d[W]['H'] for W in d}); mb = [d[W]['m_bridge'] for W in d]
    return [(f'TGT, Remark 9.6: on {len(d)} tree words of heights {H[0]}-{H[-1]}, m^2 times the largest distance between the ends stays '
             f'between {min(vals):.1f} and {max(vals):.1f} for m = 25, 50, 100, 200, 400 (printed 4.2 and 67.4)',
             len(d) == 13 and H == [1, 2, 3, 4] and (f'{min(vals):.1f}', f'{max(vals):.1f}') == ('4.2', '67.4')),
            (f'TGT, Remark 9.6: ... and changes by less than 1% from m = 200 to 400 (largest change {100 * lev:.2f}%)', lev < 0.01),
            (f'TGT, Remark 9.6: the bridge bound first certifies a tree cell between m = {min(mb)} and m = {max(mb)} (printed 16 and 281)',
             (min(mb), max(mb)) == (16, 281))]


def chk_rate(out):
    n, nmax = int(num(r'(\d+) random T_G cells \(n = \d+\.\.(\d+) steps', out)), int(num(r'(\d+) random T_G cells \(n = \d+\.\.(\d+) steps', out, 2))
    med, mx = float(num(r'at 1024: median ([\d.]+), max ([\d.]+)', out)), float(num(r'at 1024: median ([\d.]+), max ([\d.]+)', out, 2))
    return [(f'TGT, Remark 9.6: on {n} random cells of T_G with up to {nmax} steps the median constant is {med:.1f} and the largest '
             f'{mx:.0f} (printed 300, 391, 5.5, 978)', (n, nmax, f'{med:.1f}', f'{mx:.0f}') == (300, 391, '5.5', '978'))]


def chk_offwindow(out):
    d = rec('s1173_offwindow.json'); z = d['rs5']
    W = {r['W']: r for r in d['words']}
    return [(f'TGT, Remark 9.6: wholly off the limit e-window -- RSRS up to m = {W["RSRS"]["last_off"]}, SSRSSR up to '
             f'{W["SSRSSR"]["last_off"]}, RTRT up to {W["RTRT"]["last_off"]}, thresholds {W["RSRS"]["threshold"]}, '
             f'{W["SSRSSR"]["threshold"]}, {W["RTRT"]["threshold"]} (printed 15, 15, 21; 6, 6, 10)',
             [W[w]['last_off'] for w in ('RSRS', 'SSRSSR', 'RTRT')] == [15, 15, 21]
             and [W[w]['threshold'] for w in ('RSRS', 'SSRSSR', 'RTRT')] == [6, 6, 10]),
            (f'TGT, Remark 9.6: at its threshold m = {z["m_star"]} the region of (RS)^5 sits {z["gap"]:.4f} in e from a limit window '
             f'{z["limit_width"]:.2e} wide (printed 0.0045, about 1e-6)', f'{z["gap"]:.4f}' == '0.0045' and z['m_star'] == 12
             and 3e-7 < z['limit_width'] < 3e-6),
            ('TGT, Remark 9.6: control -- RT, TT meet their limit windows from the threshold on', all(r['last_off'] is None for r in d['control'])
             and d['all_ok'])]


def chk_treethr(out):
    d = rec('s1129_tree_threshold.json'); tag = '' if FULL else ' (record)'
    r = [x for x in d['rows'] if x['W'] == 'RS' * 5][0]
    e0, e1 = r['edge_e']; Z = r['Z']
    return [(f'TGT, Remark 9.6{tag}: (RS)^5 alive from m* = {Z["m_star"]} = 2H + 2, at e = {Z["e_star"]:.4f}, {e0 - Z["e_star"]:.4f} below '
             f'a limit window of width {e1 - e0:.2e} (printed 0.0045, about 1e-6)', Z['m_star'] == 12 and f'{e0 - Z["e_star"]:.4f}' == '0.0045'
             and 3e-7 < e1 - e0 < 3e-6)]


def chk_lifttg(out):
    d = rec('s1143_lift_tg.json'); B = d['B']
    mx = max(max(abs(x) for x in r['rows'][-1]['de']) for r in B); md = max(r['rows'][-1]['dend'] for r in B)
    np_ = {len(r['rows']) for r in B}
    ax = max(max(abs(x) for x in row['de']) for r in B for row in r['rows']); ad = max(row['dend'] for r in B for row in r['rows'])
    return [(f'TGT, Remark 9.11: on {len(B)} class points and {"five" if np_ == {5} else np_} panels each, m^2|e_m - 2G*| and m^2 times the largest end distance '
             f'level off; largest values {ax:.1f} and {ad:.1f}, at the last panel {mx:.1f} and {md:.1f} (printed 59, five, 12.7, 74.7; 12.3, 71.1)',
             len(B) == 59 and np_ == {5} and (f'{ax:.1f}', f'{ad:.1f}', f'{mx:.1f}', f'{md:.1f}') == ('12.7', '74.7', '12.3', '71.1')
             and all(r['ok'] for r in B))]


# ------------------------------------------------------------------------------------------------ Section 10 (Examples, Tables)
TAB_A = [('0.237062', '0.735703', 4, ''), ('0.735703', '0.764909', 58, None), ('0.764909', '0.765633', 230, None),
         ('0.765633', '0.766950', 342, None), ('0.766950', '0.768722', 198, None), ('0.768722', '0.819742', 54, None),
         ('0.819742', '0.879555', 40, 'RTR'), ('0.879555', '0.941836', 24, 'RT'), ('0.941836', '1.000000', 8, 'R')]
TAB_B1 = {  # word: (H, limit, [(m, lo, hi)]) ; '1' / '2' = alive at that end, '*' = cut end
    'R': (1, ('1', '5/4'), [(4, '1', '1.22583'), (8, '1', '1.24259'), (40, '1', '1.24966')]),
    'T': (1, ('7/5', '3/2'), [(4, '1.37739', '1.52385*'), (8, '1.39406', '1.50528*'), (40, '1.39974', '1.50022*')]),
    'RS': (1, ('5/4', '9/7'), [(4, '1.19217', '1.25910'), (8, '1.23633', '1.27803'), (40, '1.24941', '1.28537')]),
    'SR': (1, ('3/2', '11/7'), [(4, '1.43269*', '1.55693'), (8, '1.48410*', '1.56702'), (40, '1.49932*', '1.57122')]),
    'RR': (2, ('1', '7/6'), [(6, '1', '1.14206'), (10, '1', '1.15716'), (40, '1', '1.16602')]),
    'RT': (2, ('11/9', '5/4'), [(6, '1.20112', '1.23953*'), (10, '1.21432', '1.24564*'), (40, '1.22169', '1.24969*')]),
    'TT': (2, ('7/5', '17/12'), [(6, '1.38850*', '1.41127'), (10, '1.39577*', '1.41449'), (40, '1.39972*', '1.41651')]),
    'RTR': (3, ('21/17', '5/4'), [(8, '1.22485', '1.24505*'), (12, '1.23049', '1.24744*'), (40, '1.23483', '1.24974*')])}
TAB_B2 = {
    '': (0, ('2/3', '1'), [(3, '0.71331', '1'), (7, '0.67586', '1'), (40, '0.66697', '1')]),
    'R': (1, ('4/5', '1'), [(5, '0.83404', '1'), (9, '0.81090', '1'), (40, '0.80058', '1')]),
    'T': (1, ('4/7', '3/5'), [(5, '0.57963', '0.61954'), (9, '0.57410', '0.60561'), (40, '0.57157', '0.60029')]),
    'RR': (2, ('6/7', '1'), [(7, '0.88327', '1'), (11, '0.86791', '1'), (40, '0.85799', '1')]),
    'RT': (2, ('10/13', '7/9'), [(7, '0.78367', '0.79488'), (11, '0.77524', '0.78474'), (40, '0.76970', '0.77832')]),
    'TR': (2, ('6/11', '5/9'), [(7, '0.54697', '0.56003'), (11, '0.54613', '0.55729'), (40, '0.54551', '0.55569')]),
    'RTT': (3, ('24/31', '7/9'), [(9, '0.78349', '0.78835'), (13, '0.77873', '0.78286'), (40, '0.77469', '0.77833')])}
TAB_B3 = [(7, '0.787890', '0.076591', '0.544766'), (8, '0.784423', '0.079803', '0.544917'), (11, '0.779015', '0.084892', '0.545163'),
          (40, '0.773222', '0.090432', '0.545432')]


def window_str(row, a, b, cut):
    """The printed form of a record row: ends to 5 digits, '*' on cut ends, the panel end where alive there."""
    ed = row['edges']; lo = a if row['alive_at_a'] else None; hi = b if row['alive_at_b'] else None
    ups = [x for x in ed if x['dir'] == 'up']; dns = [x for x in ed if x['dir'] == 'down']
    f = lambda x: r5(x['e']) + ('*' if cut and x['kind'] == 'cut' else '')
    if lo is None and ups:
        lo = f(ups[0])
    if hi is None and dns:
        hi = f(dns[-1])
    return lo, hi


def chk_examples(out):
    d = rec('s1156_tgt_examples.json'); res = []
    t9, t6 = d['table1']
    fam9 = [c['fam'] for c in t9['cells']]
    res.append((f'TGT, Section 1 (1) / Example 10.1: at m = 9, G = 0.618, {fam9.count("T:UD")} of the {len(fam9)} staying cells are not '
                f'tree cells (printed five of the nine)', len(fam9) == 9 and fam9.count('T:UD') == 5))
    ok = (r6(t9['stay']) == '0.237062' and r5(t9['ratios'][0]) == '1.61634' and r5(t9['lam']) == '1.97339' and t9['Hmax'] == 3
          and t9['spine'] == 'R' and t9['stop'] == 'gap' and t9['agree']
          and sorted(t9['candidates']) == sorted(['', 'R', 'RS', 'RSR', 'RSRR', 'RT', 'RTR'])
          and sorted(w for w, v in t9['candidates'].items() if v) == sorted(['', 'R', 'RT', 'RTR']))
    res.append(('TGT, Example 10.1: G = 0.618034, staying part (0.237062, 1), nine cells; kappa_0 = 1.61634 < lambda = 1.97339, Hmax = 3; '
                'spine R stopped in the gap; candidates {(), R, RS, RSR, RSRR, RT, RTR}, non-empty exactly (), R, RT, RTR = the tree cells',
                ok and r6(t9['e'] / 2) == '0.618034'))
    got = [(r6(c['lo']), r6(c['hi']), c['hits'], c['word'] if c['fam'] == 'T:tree' else None) for c in t9['cells']]
    res.append(('TGT, Table 2 (tab:A): the nine cells at m = 9, ends to 6 digits, hits 4, 58, 230, 342, 198, 54, 40, 24, 8, words',
                got == TAB_A and all(c['fam'] == 'T:UD' for c in t9['cells'] if c['word'] is None)))
    tr6 = [(w, r6(v[0]), r6(v[1])) for w, v in t6['candidates'].items() if v]
    hits6 = {c['word']: c['hits'] for c in t6['cells']}
    oth = [c for c in t6['cells'] if c['fam'] != 'T:tree']
    ok6 = (r6(t6['stay']) == '0.703144' and len(t6['cells']) == 6 and t6['spine'] == 'SSRS' and t6['stop'] == 'gap'
           and len(t6['candidates']) == 13 and t6['agree']
           and sorted(tr6) == sorted([('SS', '0.703144', '0.941821'), ('SSRS', '0.984631', '1.000000'), ('SSRSS', '0.941821', '0.944098'),
                                      ('SSRSSR', '0.944098', '0.953459'), ('SSRST', '0.967969', '0.984631')])
           and [hits6[w] for w in ('SS', 'SSRS', 'SSRSS', 'SSRSSR', 'SSRST')] == [8, 34, 48, 116, 102]
           and len(oth) == 1 and (r6(oth[0]['lo']), r6(oth[0]['hi']), oth[0]['hits']) == ('0.953459', '0.967969', 142))
    res.append(('TGT, Example 10.1 at (6, 1.7): staying part (0.703144, 1), six cells, spine SSRS stopped in the gap, thirteen candidates; '
                'five tree cells with their ends and hits 8, 34, 48, 116, 102; the sixth (0.953459, 0.967969), 142 hits, not a tree word', ok6))
    # Table 3 (tab:B1)
    bad = []
    for W, (Hh, lim, cols) in TAB_B1.items():
        r = d['table2'][W]
        if r['H'] != Hh or r['limit_q'] != [q for q in lim if q != '1']:
            bad.append((W, 'limit', r['limit_q']))
        for m, lo, hi in cols:
            g = window_str(r['rows'][str(m)], '1', '2', True)
            if g != (lo, hi):
                bad.append((W, m, g, (lo, hi)))
    res.append((f'TGT, Table 3 (tab:B1): the e-windows of the eight tree words at m = 2H + 2, 2H + 6, 40 (5 digits, cut ends *) and the '
                f'limit windows{"; differ: " + str(bad) if bad else ""}', not bad))
    gaps = [d['table2']['RT']['rows'][str(m)]['edges'][0]['m2gap'] for m in (6, 10, 40, 200)]
    res.append((f'TGT, Example 10.2: m^2(e_-(m) - 11/9) for RT = {", ".join(f"{g:.2f}" for g in gaps)} at m = 6, 10, 40, 200 '
                f'(printed -0.76, -0.79, -0.85, -0.87)', [f'{g:.2f}' for g in gaps] == ['-0.76', '-0.79', '-0.85', '-0.87']))

    def m2range(tab, key):
        v = []
        for W, (Hh, lim, cols) in tab.items():
            for m in [c[0] for c in cols] + [200]:
                for x in d[key][W]['rows'][str(m)]['edges']:
                    if x['m2gap'] is not None:
                        v.append(abs(x['m2gap']))
        return min(v), max(v)
    a, b = m2range(TAB_B1, 'table2')
    res.append((f'TGT, Example 10.2: each end of Table 3 inside the panel, m^2 times its distance to the limit between {a:.2f} and {b:.2f} '
                f'at the panels of the table and at m = 200 (printed 0.19 and 1.12)', (f'{a:.2f}', f'{b:.2f}') == ('0.19', '1.12')))
    bl = d['checks']['below']
    res.append((f'TGT, Example 10.2, below the threshold: at (5, 1.07) the recursion returns ({r6(bl["interval"][0])}, '
                f'{r6(bl["interval"][1])}), a billiard cell with {bl["hits"]} hits; RR has {bl["RR_hits_m6"]} at m = 6; cos 6alpha = '
                f'{bl["cos6a"]:.2f} (printed (0.661051, 0.924213), 10, 12, -0.13)',
                (r6(bl['interval'][0]), r6(bl['interval'][1])) == ('0.661051', '0.924213') and bl['billiard_cell'] and bl['hits'] == 10
                and bl['RR_hits_m6'] == [12] and f'{bl["cos6a"]:.2f}' == '-0.13'))
    # Table 4 (tab:B2)
    bad = []
    for p, (Hh, lim, cols) in TAB_B2.items():
        r = d['table3'][p]
        if r['limit_q'] != [q for q in lim if q != '1']:
            bad.append((p, 'limit', r['limit_q']))
        for m, lo, hi in cols:
            g = window_str(r['rows'][str(m)], '0.5', '1', False)
            if g != (lo, hi):
                bad.append((p, m, g, (lo, hi)))
    res.append((f'TGT, Table 4 (tab:B2): the e-windows of the seven partner cells at m = 2H + 3, 2H + 7, 40 and the limit windows'
                f'{"; differ: " + str(bad) if bad else ""}', not bad))
    a, b = m2range(TAB_B2, 'table3')
    res.append((f'TGT, Example 10.3: every end below 1, m^2 times its distance to the limit between {a:.2f} and {b:.2f} at the panels of '
                f'the table and at m = 200 (printed 0.07 and 1.38)', (f'{a:.2f}', f'{b:.2f}') == ('0.07', '1.38')))
    # Table 5 (tab:B3), Example 10.4
    T4 = {t['m']: t for t in d['table4']}
    got = [(m, r6(T4[m]['e']), r6(T4[m]['cells'][0]['hi']), r6(T4[m]['cells'][1]['hi'])) for m in (7, 8, 11, 40)]
    words = all([c['word'] for c in T4[m]['cells']] == ['RT', '', None] and [c['hits'] for c in T4[m]['cells']] == [26, 6, 2]
                for m in T4)
    res.append(('TGT, Table 5 (tab:B3) and Example 10.4: e_m and the three cells C(RT), C(), u at m = 7, 8, 11, 40, 6 digits; exactly these '
                'three words with 26, 6 and 2 hits', got == TAB_B3 and words))
    e7 = T4[7]['e']; e80 = T4[80]['e']; s7 = T4[7]['cells'][0]['hi']; s80 = T4[80]['cells'][0]['hi']
    v = (49 * (e7 - 17 / 22), 6400 * (e80 - 17 / 22), 49 * (1 / 11 - s7), 6400 * (1 / 11 - s80))
    w7 = d['table3']['RT']['rows']['7']['edges']
    res.append((f'TGT, Example 10.4: m^2(e_m - 2G*) from {v[0]:.2f} to {v[1]:.2f}, m^2(1/11 - s) from {v[2]:.2f} to {v[3]:.2f} between m = 7 '
                f'and 80 (printed 0.74 to 0.80, 0.70 to 0.77); e_7 = {r6(e7)} in ({r6(w7[0]["e"])}, {r6(w7[-1]["e"])}) (printed 0.787890 in '
                f'(0.783666, 0.794885))', [f'{x:.2f}' for x in v] == ['0.74', '0.80', '0.70', '0.77'] and r6(e7) == '0.787890'
                and (r6(w7[0]['e']), r6(w7[-1]['e'])) == ('0.783666', '0.794885') and w7[0]['e'] < e7 < w7[-1]['e']))
    ch = d['checks']
    res.append(('TGT, Section 11 item 1: in Tables 2 and 5 and at (6, 1.7) every tree and partner cell found by propagation equals its '
                'closed form to 1e-8, and the non-empty candidates are exactly the tree cells (asserted in the script)',
                t9['agree'] and t6['agree'] and 'Table 4' in out))
    res.append((f'TGT, Section 11 item 2: at 20 window ends ({ch["tree"][0]} tree, {ch["partner"][0]} partner) the word is present on the '
                f'predicted side at e +- 3e-5 and absent on the other ({ch["tree"][0] + ch["partner"][0]} of 20)',
                ch['tree'] == [11, 11] and ch['partner'] == [9, 9]))
    return res


def chk_digits(out):
    d = rec('s1173_tgt_digits.json'); m6 = d['m6']; nt = d['m9_nontree']
    return [(f'TGT, Example 10.1: the e-window of RS at m = 9 is ({r6(d["RS_m9"][0])}, {r6(d["RS_m9"][-1])}), above e = 1.236068 '
             f'(printed (1.239145, 1.279547))', (r6(d['RS_m9'][0]), r6(d['RS_m9'][-1])) == ('1.239145', '1.279547')
             and d['RS_m9'][0] > math.sqrt(5) - 1),
            (f'TGT, Example 10.1: the other five cells have length {r6(nt["length"])}, {100 * nt["share"]:.0f}% of the staying part (printed '
             f'0.084039, 11%)', nt['n'] == 5 and r6(nt['length']) == '0.084039' and f'{100 * nt["share"]:.0f}' == '11'),
            (f'TGT, Example 10.1 at (6, 1.7): rho - lambda = {r5(m6["rho_minus_lam"])} between 1/rho_1 = {r5(m6["inv_rho1"])} and rho_2 = '
             f'{r5(m6["rho2"])} (printed 0.84466, 0.51344, 1.43420)', (r5(m6['rho_minus_lam']), r5(m6['inv_rho1']), r5(m6['rho2']))
             == ('0.84466', '0.51344', '1.43420') and m6['spine'] == 'SSRS'),
            ('TGT, Example 10.1: control -- the same window finder gives Table 3\'s RS window at m = 8', d['all_ok'])]


def chk_exact(out):
    d = rec('s1173_exact_window.json'); ex, sw = d['exact'], d['sufficient']
    return [(f'TGT, Example 10.2: for T at m = 4 the sufficient conditions hold on ({r6(sw[0])}, {r6(sw[1])}), the region is non-empty on '
             f'({r6(ex[0][0])}, {r6(ex[-1][0])}), its upper end a cut end (printed (1.377387, 1.509641), (1.377387, 1.523854))',
             (r6(sw[0]), r6(sw[1]), r6(ex[0][0]), r6(ex[-1][0])) == ('1.377387', '1.509641', '1.377387', '1.523854')
             and ex[-1][2] == 'cut'),
            ('TGT, Example 10.2: control -- at core ends (RS, m = 4) the two windows coincide', d['control']['fires'] and d['all_ok'])]


STEPS = [  # (script, args, check, long)
    ('s1169_fig_unfold.py', [], chk_unfold, False),
    ('s1168_fig_stair.py', [], chk_stair, False),
    ('s1169_fig_atlas.py', [], chk_atlas, False),
    ('s1169_fig_rstep.py', [], chk_rstep, False),
    ('s1168_fig_regions.py', [], chk_regions, False),
    ('s1168_fig_chain.py', [], chk_chain, False),
    ('s1169_fig_spine.py', [], chk_spine, False),
    ('s1173_cap_leak.py', [], chk_capleak, False),
    ('s1170_sliver_witness.py', [], chk_sliver, False),
    ('s1137_pair_gen.py', [], chk_pairgen, True),
    ('s1173_climb_window.py', [], chk_climb, False),
    ('s1142_lift_k.py', [], chk_liftk, True),
    ('s1173_zoom_commute.py', [], chk_zoom, False),
    ('s1165_height_tail.py', [], chk_height, False),
    ('s1166_partner_tail.py', [], chk_partner, False),
    ('s1173_omega_audit.py', [], chk_omega, False),
    ('s1149_mesh.py', [], chk_mesh, False),
    ('s1149_cell_rate.py', [], chk_rate, False),
    ('s1173_offwindow.py', [], chk_offwindow, False),
    ('s1129_tree_threshold.py', [], chk_treethr, True),
    ('s1143_lift_tg.py', [], chk_lifttg, False),
    ('s1156_tgt_examples.py', [], chk_examples, False),
    ('s1173_tgt_digits.py', [], chk_digits, False),
    ('s1173_exact_window.py', [], chk_exact, False),
]


def main():
    allok, t0 = True, time.time()
    for script, args, chk, long in STEPS:
        t = time.time()
        if long and not FULL:
            out, dt, head = '', 0.0, f'-- {script} (record data/{script[:-3]}.json, not re-run; --full re-runs it)'
        else:
            if long:                                   # s1137_pair_gen resumes past the rows already in its record: move it aside
                r = os.path.join(HERE, 'data', script[:-3] + '.json')
                if os.path.exists(r):
                    os.replace(r, r[:-5] + '.shipped.json')
            p = subprocess.run([sys.executable, os.path.join(HERE, script)] + args, capture_output=True, text=True, cwd=HERE)
            dt = time.time() - t
            if p.returncode != 0:
                print(f'FAIL  {script} exited {p.returncode} ({dt:.0f} s)\n{p.stderr[-2000:]}', flush=True)
                allok = False
                continue
            out, head = p.stdout, f'-- {script} ({dt:.0f} s)'
        try:
            rows = chk(out)
        except Exception as ex:                        # a missing line is a failure, not a crash
            rows = [(f'{script}: output not as expected ({type(ex).__name__}: {ex})', False)]
        print(head)
        for label, ok in rows:
            print(f"   {'OK  ' if ok else 'FAIL'}  {label}")
            allok &= bool(ok)
        sys.stdout.flush()
    print(f"\n{'ALL OK' if allok else 'SOME CHECKS FAILED'}  ({time.time() - t0:.0f} s)")
    sys.exit(0 if allok else 1)


if __name__ == '__main__':
    main()
