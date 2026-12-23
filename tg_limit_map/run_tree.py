"""Run every script of paper IV in order and check each one's output against what the paper prints; exit nonzero if anything fails.

  IV   The limit map of perpendicular beams in right triangles IV: the staying cells, generated and counted by one Farey tree

  python run_tree.py           the seven figures, the checks of Lemma 3.3, Lemma 3.4 and Proposition 3.5, and the measurement
                               of Remark 5.7, the rate (about two minutes on one core)

IV's proofs use no computation. The scripts are the research keepers, copied (see README.md and MANIFEST.md); each writes its figure
to figs/tree_*.pdf (fig_*.pdf in the paper's source) or its record to data/. Every check line names the statement it reproduces,
with the statement numbers of the current version. Same layout as run_all.py (papers I, II, III), which this file does not touch.
"""
import math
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


def chk_farey(out):
    n = int(num(r'CONTROL: (\d+) words <-> the (\d+) odd-odd Farey edges', out))
    m = int(num(r'CONTROL: (\d+) words <-> the (\d+) odd-odd Farey edges', out, 2))
    return [(f'IV, Figure 5 / Theorem 2.6(ii): the cells\' X-ranges are exactly the odd-odd Farey edges in (0, 3) with denominators '
             f'<= 15, each once ({n} words, {m} edges)', n == m == 147),
            ('IV, Figure 5 / Remark 2.9 (the dual tree): both dual vertices of every drawn edge have even denominator',
             'both dual vertices of every edge have even denominator' in out)]


def chk_circle(out):
    n = int(num(r'CONTROL: (\d+) launches of Z', out))
    f = num(r'breaks the agreement on (\d+/\d+) launches', out)
    return [(f'IV, Figure 2 / Lemma 2.1: {n} launches of Z return, arc visits = the Aaronson-Keane walk, ell = 2N + 2 = 2 p_X(u_0) = '
             'the exact T_G closing hit, all stay', n == 171 and '0 non-returning' in out),
            ('IV, Figure 2: the drawn launch X = 2047/970, theta = 107/970 (the caption\'s values)',
             'X = 2047/970' in out and 'theta = 107/970' in out),
            (f'IV, Figure 2: control fires (wrong start u_0 = v/2 breaks {f})', f == f'{n}/{n}')]


def chk_window(out):
    a, b = num(r'CONTROL atlas \(Lmax \d+\): (\d+)/(\d+) drawn', out), num(r'CONTROL atlas \(Lmax \d+\): (\d+)/(\d+) drawn', out, 2)
    f = num(r'parity reversed, (\d+/\d+) words fail', out)
    t = f.split('/')
    return [(f'IV, Figure 4 / Theorem 2.6(iv): {a}/{b} drawn cells are staying atlas cells with ell = ell(W(B)) + 2', a == b == '25'),
            (f'IV, Figure 4: control fires (parity reversed: {f} words fail)', t[0] == t[1] and int(t[0]) > 0)]


def chk_panel(out):
    n = int(num(r'CONTROL \(1\): (\d+) staying atlas cells', out))
    d = int(num(r'parity reversed, (\d+) cells differ', out))
    return [(f'IV, Figure 1 / Theorems 1-2: the staying atlas cells with ell <= 20 are exactly the theorems\' cells ({n}, L_1 '
             'included)', n == 28),
            (f'IV, Figure 1: control fires (parity reversed: {d} cells differ)', d > 0)]


def chk_tree(out):
    a = num(r'CONTROL atlas: (\d+)/(\d+) drawn cells checked', out)
    return [(f'IV, Figure 3 / Theorem 2.6(ii)-(iii): {a} drawn cells with ell <= 60, X <= 6 are atlas cells with Theorem 2.6(iii)\'s '
             'ell; X-range = 1 + W((0, 1))', a == '39'),
            ('IV, Figure 3(a): areas 1/12 + 1/12 + 1/48 + 1/16 = 1/4', 'CONTROL decomposition' in out),
            ('IV, Figure 3(c): the rung (0, 3/5) on X0 and the rescaling onto X1', 'CONTROL (c): rung (0, 3/5) on X0' in out)]


def chk_ztail(out):
    I = float(num(r'\(B\) int Upsilon/\(1\+z\) = ([0-9.]+)', out))
    Ic = float(num(r'unaccelerated 80 steps: ([0-9.]+)', out))
    C = float(num(r'-> C = ([0-9.]+)\)', out))
    cu = [(float(m.group(1)), float(m.group(2))) for m in re.finditer(r'log Q = ([0-9.-]+)\s+c_U = ([0-9.]+)', out)]
    want_C = 4 / math.pi ** 2 * (0.5 + 0.5772156649015329 + 0.5699609930945 - 4 * math.log(2) / 3)
    return [('IV, Lemma 3.3: the innermost-letter recursion = the cells of Theorem 2.6(iii), the pairs (a, b) are exactly the '
             'coprime a < b, a + b odd (bijection), delta = 1 + a Upsilon(a/b) exact (0 mismatches)',
             'mismatches 0' in out and 'True' in num(r'\(A\)[^\n]*', out, 0)),
            (f'IV, Lemma 3.4: int_0^1 Upsilon(z) dz/(1 + z) = {I:.6f} (paper: 1/2); control (80 unaccelerated steps) {Ic:.4f} misses',
             abs(I - 0.5) < 1e-4 and abs(Ic - 0.5) > 3e-3),
            (f'IV, Proposition 3.5 / Theorem 4(ii): c_Z = {C:.5f} (paper: 0.29301...)', abs(C - 0.29301) < 1e-5 and abs(want_C - 0.29301) < 1e-5),
            (f'IV, Proposition 3.5, proof (a): Q U(Q) - (2/pi^2) log Q at Q = 1e4, 1e5 within 1e-3 of c_U ({cu})',
             len(cu) == 2 and all(abs(a - b) < 1e-3 for a, b in cu))]


def chk_rate(out):
    import json
    d = json.load(open(os.path.join(HERE, 'data', 'tree_count_rate.json')))
    s = d['by_L']['4/pi^2']
    med = [s[str(L)]['med_rel_lnL'] for L in (50, 200, 800, 3200)]
    iqr = [s[str(L)]['iqr_rel_lnL'] for L in (50, 200, 800, 3200)]
    a50, a3200 = s['50']['med_abs_rel'], s['3200']['med_abs_rel']
    return [(f'IV, Remark 5.7 (the rate): 400 theta, L = 50, 200, 800, 3200; median r log L {[round(x, 2) for x in med]} (paper: about '
             f'0.55 at every L), IQR {[round(x, 1) for x in iqr]} (paper: about 4)',
             d['n_theta'] == 400 and all(0.4 <= x <= 0.7 for x in med) and all(3 <= x <= 5 for x in iqr)),
            (f'IV, Remark 5.7 (the rate): median |r| {a50:.2f} at L = 50, {a3200:.2f} at L = 3200 (paper: 0.33, 0.19)',
             round(a50, 2) == 0.33 and round(a3200, 2) == 0.19),
            (f'IV, Remark 5.7 (the rate): control (normalisation 12/pi^2) fires: {d["CONTROL_FIRES"]}', d['CONTROL_FIRES'] is True)]


def chk_defect(out):
    n = num(r'CONTROL \(1\)-\(3\): (\d+)/(\d+) words', out); m = num(r'CONTROL \(1\)-\(3\): (\d+)/(\d+) words', out, 2)
    f = num(r'S/T swapped fails on (\d+)/(\d+) words', out)
    return [(f'IV, Figure 6 / Lemma 3.3: on all {m} words of length <= 7, Lemma 3.3(i) = the rules of Theorem 2.6(iii), the region rule '
             f'recovers W, delta = 1 + a Upsilon(a/b) exact ({n}/{m})', n == m == '3280'),
            ('IV, Figure 6: the drawn cell SSTR(B), (4, 19, 3) -> (4, 11, 3) -> (3, 4, 3) -> (2, 3, 2) -> (1, 2, 1) (the caption)',
             'path (4,19;3) -> (4,11;3) -> (3,4;3) -> (2,3;2) -> (1,2;1)' in out),
            (f'IV, Figure 6: control fires (S/T swapped fails on {f} words)', int(f) > 1640)]


def chk_spikes(out):
    n = int(num(r'CONTROL \(1\): (\d+) steps', out))
    ms = [int(x) for x in re.findall(r'largest-jump block m = (\d+)', out)]
    return [(f'IV, Figure 7 / Proposition 5.3(i): the digit formula of Remark 5.6 has the blocks of the exact rung map of Lemma 5.1 '
             f'({n} steps on the three theta); parity-swap control fires', n > 0 and 'parity-swapped blocks differ on all 3' in out),
            (f'IV, Figure 7: the labelled blocks m = {ms} (the figure: 337, 387, 17847)', ms == [337, 387, 17847])]


STEPS = [('tree_fig_panel.py', [], chk_panel), ('tree_fig_circle.py', [], chk_circle), ('tree_fig_tree.py', [], chk_tree),
         ('tree_fig_window.py', [], chk_window), ('tree_fig_farey.py', [], chk_farey), ('tree_fig_defect.py', [], chk_defect),
         ('tree_ztail_constant.py', [], chk_ztail),
         ('tree_count_rate.py', [], chk_rate), ('tree_fig_spikes.py', [], chk_spikes)]


def main():
    only = [a for a in sys.argv[1:] if a.endswith('.py')]
    bad, T0 = [], time.time()
    for script, args, post in STEPS:
        if only and script not in only:
            continue
        name = ' '.join([script] + args)
        print(f'=== {name}', flush=True)
        t0 = time.time()
        p = subprocess.run([sys.executable, os.path.join(HERE, script)] + args, cwd=HERE, capture_output=True, text=True)
        tail = (p.stdout.strip().split('\n') or [''])[-1]
        ok = p.returncode == 0
        print(f'  [{"ok" if ok else "FAIL"}] exit {p.returncode}; last line: {tail[:160]}  ({time.time() - t0:.0f} s)', flush=True)
        if not ok:
            print(p.stderr[-2000:])
            bad.append(name)
            continue
        try:
            res = post(p.stdout)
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
