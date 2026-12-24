"""Run every script of the count paper CNT in order and check each one's output against what the paper prints; exit nonzero if anything
fails.

  CNT  Perpendicular beams in right triangles: for all but countably many acute angles between pi/(2m + 2) and pi/(2m + 1), exactly m
       beams stay in the first pair of levels

  python run_count.py          the six items of Section 6 (Computations), Table 1 and the five figures (about three minutes on one core)

CNT's proofs use no computation. The scripts are the research keepers, copied under their research names (see README.md and
MANIFEST.md); each writes its record to data/ or its figure to figs/ (fig_*.pdf, the names of the paper's source). Every check line
names the statement it reproduces, with the statement numbers of the current version.
"""
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def num(pattern, out, k=1):
    m = re.search(pattern, out)
    if not m:
        raise ValueError(f'no match for {pattern!r}')
    return m.group(k)


def chk_countexc(out):
    rows = re.findall(r'k=(\d+) m=4 e=[\d.]+\s+cells: cuts (\d+), grid runs (\d+) \(trapped launches \d+\)\s+trapped O-fraction '
                      r'([\d.]+) period (\d+)', out)
    ks = [int(r[0]) for r in rows]
    two = all(r[1] == r[2] == '2' for r in rows)
    per = all(int(r[4]) == 6 * int(r[0]) + 2 for r in rows)
    sh = [float(r[3]) for r in rows]
    ctrl = re.findall(r'control m=(\d+) e=([\d.]+): cells cuts (\d+), grid runs (\d+), trapped O-fraction ([\d.]+)', out)
    cok = len(ctrl) == 7 and all(c[0] == c[2] == c[3] and float(c[4]) == 0 for c in ctrl)
    return [(f'CNT, Remark 4.8 / Section 6 item 1: at cos 2alpha = y_k, k = 1..12, both counts (backward cuts, runs of 2000 launches) '
             f'give 2 cells', ks == list(range(1, 13)) and two),
            ('CNT, Section 6 item 1: the invariant set has period 6k + 2 at every k', per),
            (f'CNT, Section 6 item 1: its share of L x {{O}} is between 14% and 16% ({min(sh):.3f} .. {max(sh):.3f})',
             0.135 <= min(sh) and max(sh) <= 0.165),
            (f'CNT, Section 6 item 1: control at the seven generic angles: m cells by both counts, no invariant set ({len(ctrl)})', cok)]


def chk_exact(out):
    rows = re.findall(r'k=(\d+) m=4 irreducible=(\w+) \| O3 connection to u_1 \((\d+)\); E0 enters I \(\d+\); E1 connection to u_3 '
                      r'\((\d+)\) \| min margin ([\d.e+-]+) \| period (\d+) \(margin [\d.e+-]+\) exact-identity (\w+) return-rule (\w+)', out)
    ks = [int(r[0]) for r in rows]
    rec = json.load(open(os.path.join(HERE, 'data', 's1171_countexc_exact.json')))
    mm = min(r['min_margin'] for r in rec)
    return [('CNT, Section 6 item 1 (exact): Q_k irreducible over Q, k = 1..12', ks == list(range(1, 13)) and
             all(r[1] == 'True' for r in rows)),
            ('CNT, Section 6 item 1 (exact): the orbits of u_1 and u_3 end on each other after 6k + 1 steps (difference reduces to 0), '
             'u_0 enters I', all(int(r[2]) == int(r[3]) == 6 * int(r[0]) + 1 for r in rows)),
            (f'CNT, Section 6 item 1 (exact): every distance to a window end is a non-zero polynomial, the smallest at least 1e-2 '
             f'({mm:.4f})', mm >= 1e-2),
            ('CNT, Section 6 item 1 (exact): the periodic interval -- displacement after 6k + 2 steps reduces to 0, no step is the return',
             all(int(r[5]) == 6 * int(r[0]) + 2 and r[6] == 'True' and r[7] == 'False' for r in rows))]


def chk_cells(out):
    want = [('C_1', '- u_{0} - u_{1} + 2 u_{3} + u_{4}', '0.4791', '0.3771', '4', 'e 2 e'),
            ('C_2', '- u_{0} - 2 u_{1} + u_{2} + 2 u_{3} + u_{4}', '0.8566', '0.3775', '8', 'e 2 e+2 4 e+2 2 e'),
            ('C_3', '- 3 u_{0} - 2 u_{1} + u_{2} + 3 u_{3} + 2 u_{4}', '0.9181', '0.0615', '10', 'e 2 e+2 2 e 2 e+2 2 e'),
            ('C_4', 'u_{0}', '1.0000', '0.0819', '6', 'e 2 e+2 2 e')]
    res = []
    for c, hi, hv, w, refl, lab in want:
        ok = re.search(r'\$' + re.escape(c) + r'\$ & \$[^$]*\$ & \$' + re.escape(hi) + r'\$ & \$[\d.]+\$--\$' + re.escape(hv) + r'\$ & \$'
                       + re.escape(w) + r'\$ & \$' + refl + r'\$ & \$' + re.escape(lab) + r'\$', out) is not None
        res.append((f'CNT, Table 1: cell {c} -- right end {hi.replace("{", "").replace("}", "")} [{hv}], width {w}, {refl} reflections, '
                    f'labels {lab}', ok))
    return res


def chk_recheck(out):
    res = []
    for m, keys, vals, nd, names in ((3, 337, 275, 3, ['7/10', '(-1+sqrt13)/4', '(-1+3sqrt3)/6']), (4, 163, 132, 2, ['sqrt10/4', '(4+2sqrt6)/11']),
                                     (5, 94, 74, 0, [])):
        line = num(rf'(SCAN m={m}: .*)', out)
        got = sorted(re.findall(r"'([^']+)'", num(r'count drops at \d+: (\[[^]]*\])', line)))
        ok = f'{keys} angle keys, {vals} distinct values' in line and f'count drops at {nd}:' in line and got == sorted(names)
        res.append((f'CNT, Remark 4.8 / Section 6 item 3: m = {m}: {vals} distinct values of cos 2alpha, the count drops at {nd}', ok))
    L = {n: num(rf'(  m=\d \({re.escape(n)}\)\s.*|  m=\d {re.escape(n)}\s.*)', out) for n in
         ['7/10', '(-1+sqrt13)/4', 'sqrt10/4', '(-1+3sqrt3)/6', '(4+2sqrt6)/11', '(-1+3sqrt10)/10', '(5+sqrt7)/9']}
    for n in ('7/10', '(-1+sqrt13)/4', 'sqrt10/4'):
        cc = re.findall(r'(u\d):partition point\((u\d)\)', L[n])
        conn = any(a != b and (b, a) in cc for a, b in cc)
        tr = re.search(r'trapped ([\d.]+)/([\d.]+) period (\d+)', L[n])
        res.append((f'CNT, Remark 4.8: at {n} two interior cuts are connected and F has a periodic interval (period {tr.group(3) if tr else "?"})',
                    conn and tr is not None and float(tr.group(1)) > 0 and float(tr.group(2)) > 0))
    res.append(('CNT, Remark 4.8: at (3sqrt3 - 1)/6 (m = 3, two cells) u_2 is connected to itself and nothing is trapped',
                'u2:partition point(u2)' in L['(-1+3sqrt3)/6'] and 'count 2 -> 2' in L['(-1+3sqrt3)/6'] and
                'trapped 0.000/0.000' in L['(-1+3sqrt3)/6']))
    a = L['(4+2sqrt6)/11']
    res.append(('CNT, Remark 4.8 / item 3: at (4 + 2sqrt6)/11 (e = 1.9995) a periodic interval of period 8104, two cut orbits not in I '
                'within 5e5 steps', 'e=1.99949' in a and 'period 8104' in a and a.count('cap@500000') == 2))
    res.append(('CNT, Section 6 item 3: at (3sqrt10 - 1)/10 and (5 + sqrt7)/9 (m = 5) the capped cut orbits reach I after 55141 and '
                '69325 steps; count 5', 'boundary@55141' in L['(-1+3sqrt10)/10'] and 'count 4 -> 5' in L['(-1+3sqrt10)/10'] and
                'boundary@69325' in L['(5+sqrt7)/9'] and 'count 4 -> 5' in L['(5+sqrt7)/9']))
    res.append(('CNT, Remark 4.8 / Section 6 item 4: k = 1..12, u_1\'s backward windows (O1E2O1E1O0E1)^k, u_3\'s the reversal^k, one '
                'period (E1O0E1O1E2O1)^k E2O1 up to rotation; each block moves the moment by d', 'WORDS k=1..12: ALL OK' in out))
    res.append(('CNT, Remark 4.8 / Section 6 item 4: k d + u_1 - u_3 = -2(y + 1)(cubic of y_k), symbolically; control (constant term '
                'changed) nonzero', re.search(r'IDENTITY .*: True; control .*: True', out) is not None))
    res.append(('CNT, Section 6 items 3-4: control at (m, e) = (4, 1.4) fires (no collision, nothing trapped, m cells)',
                'fires (no collision' in out))
    return res


def chk_lowhalf(out):
    s = num(r'(SUMMARY: .*)', out)
    m8 = [tuple(map(int, t.split('/'))) for t in num(r'm=8: staying/total per e=0.05..0.95:\s+(.*)', out).replace('*', '').split()]
    tot = [t[1] for t in m8]
    rng = all(2 <= int(t.split('/')[1].rstrip('*')) <= m + 1 for m in range(2, 9)
              for t in num(rf'm={m}: staying/total per e=0.05..0.95:\s+(.*)', out).split())
    return [('CNT, Section 1 / Section 6 item 5: 70 points; grids 4000 and 16000 agree at 69, the last (m = 8, e = 0.65) confirmed at '
             '64000', '70 points, N = 4000 and 16000 agree at 69; every unstable point confirmed at 64000: True' in s
             and 'm=8 e=0.65' in out),
            ('CNT, Section 1: exactly one leak cell at every point', 'exactly one leak cell at every point: True' in s),
            (f'CNT, Section 1: between 2 and m + 1 cells; at m = 8, 2 for e < 1/2 and 3, 8, 3, 4, 7 at e = 0.55..0.95 ({tot})',
             rng and tot == [2, 2, 2, 2, 2, 3, 8, 3, 4, 7])]


def chk_top(out):
    n = int(num(r'generated gates: (\d+) systems, (\d+) failures', out))
    f = int(num(r'generated gates: (\d+) systems, (\d+) failures', out, 2))
    c, d = int(num(r'control random gates: (\d+) systems, tops differ on (\d+)', out)), int(num(r'tops differ on (\d+)', out))
    return [(f'CNT, Lemma 5.2, numerical check: common top on {n} generated systems, {f} failures', f == 0 and n > 0),
            (f'CNT, Section 6 item 6: random gates -- tops differ on {d} of the {c} systems kept, {38 * 30} drawn',
             (c, d) == (1138, 1137))]


def chk_unfold(out):
    return [('CNT Figure 1 (fig:unfold, also in TGT): Lemma 2.1 on 20000 random hits; control (shifted windows) fires',
             'Lemma lem:window holds on 20000 random hits' in out and 'CONTROL (3) fires' in out
             and os.path.exists(os.path.join(HERE, 'figs', 'fig_unfold.pdf')))]


def chk_partitions(out):
    b = re.findall(r'\(([\d.]+), [\d.]+, \'[OE]\'\)', out)
    return [(f'CNT, Figure 2: the cell boundaries on I at (4, 1.1) = Table 1\'s ends ({b})',
             b == ['0.4791', '0.85658', '0.91808'] and os.path.exists(os.path.join(HERE, 'figs', 'fig_partitions.pdf')))]


def chk_figs(out):
    ok = all(os.path.exists(os.path.join(HERE, 'figs', f'fig_{s}.pdf')) for s in ('beams', 'chains', 'exception'))
    return [('CNT, Figure 4: hits on L_1 up to the return = Table 1 (4, 8, 10, 6)', 'hits on L_1 per cell [4, 8, 10, 6]' in out),
            ('CNT, Figure 5: four trapped pieces at each stage, u_1 runs into u_3 after six steps',
             len(re.findall(r'\([\d.]+, [\d.]+\)', num(r'trapped O (.*) E ', out))) == 4 and 'connection steps 6' in out),
            ('CNT, Figures 3, 4, 5 written', ok)]


STEPS = [
    ('s1171_countexc.py', ['12'], chk_countexc),
    ('s1171_countexc_exact.py', [], chk_exact),
    ('s1171_cells_table.py', [], chk_cells),
    ('s1173_countexc_recheck.py', [], chk_recheck),
    ('s1172_lowhalf_scan.py', [], chk_lowhalf),
    ('s1171_top_check.py', [], chk_top),
    ('s1169_fig_unfold.py', [], chk_unfold),
    ('s1171_fig_partitions.py', [], chk_partitions),
    ('s1172_figs.py', [], chk_figs),
]


def main():
    allok, t0 = True, time.time()
    for script, args, chk in STEPS:
        t = time.time()
        p = subprocess.run([sys.executable, os.path.join(HERE, script)] + args, capture_output=True, text=True, cwd=HERE)
        dt = time.time() - t
        if p.returncode != 0:
            print(f'FAIL  {script} exited {p.returncode} ({dt:.0f} s)\n{p.stderr[-2000:]}')
            allok = False
            continue
        try:
            rows = chk(p.stdout)
        except Exception as ex:                        # a missing line is a failure, not a crash
            rows = [(f'{script}: output not as expected ({ex})', False)]
        print(f'-- {script} ({dt:.0f} s)')
        for label, ok in rows:
            print(f"   {'OK  ' if ok else 'FAIL'}  {label}")
            allok &= bool(ok)
    print(f"\n{'ALL OK' if allok else 'SOME CHECKS FAILED'}  ({time.time() - t0:.0f} s)")
    sys.exit(0 if allok else 1)


if __name__ == '__main__':
    main()
