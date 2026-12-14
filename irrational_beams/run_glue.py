"""Run every script of the gluing note in order, and check each one's output against the figures the note prints; exit nonzero if
anything fails. The note: "Irrational right triangles with finitely many perpendicular beams: the angle equations of a
continued-fraction class are matrix products" (in preparation; the third paper of this directory, after the Theorem A note and the
correspondence paper, whose checks are run_all.py's and are untouched by this runner).

  python run_glue.py           (about ten minutes on one core, nothing sampled)

Every check of the note's Appendix A, *Computations*, in the order the appendix lists them, each with the control the appendix
names (each control must fire), and the figures the body prints from these computations: Example 1.1 and the e_2 after Corollary
5.1 (recomputed here, in the runner, from the deposited modules), Figures 1 and 3 (glue_fig_tiling.py, glue_fig_copy.py; Figure 2
is TikZ and has no code), Remark 6.1 (glue_bz_geometry.py). Exact (Fractions or sympy) except where a label says floating point.
No proof in the note uses a computation except the symbolic simplification in the proof of Corollary 5.2, which glue_oneblock.py
reproduces. The scripts are the research keepers, copied (see README.md and MANIFEST.md); records to data/, figures to figs/.
Statement numbers: the note's current compile (Lemmas 3.1, 3.3-3.5, Propositions 3.6, 3.7, Remark 3.8, Theorem 4.2, Corollaries
5.1, 5.2, Remarks 2.4, 6.1, 6.3, Example 3.9, equations (1.5), (1.6), Figures 1-3).
"""
import json
import os
import re
import subprocess
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, 'data')


def load(name):
    with open(os.path.join(D, name)) as f:
        return json.load(f)


def grab(pat, out, conv=int):
    m = re.search(pat, out)
    return tuple(conv(g) for g in m.groups()) if m else None


def chk_proof(out):
    n0 = grab(r'\(L0\) pair = walk functional: (\d+) launches x (\d+) z', out)
    n123 = grab(r'\(L1\) D = zU: (\d+)\s+\(L2\) Ralston on \(U, K-, K\+\): (\d+)\s+\(L3\) flip: (\d+)', out)
    ctrl = grab(r'flip with I- for I\+ breaks on (\d+)/(\d+); R2 without K-\' breaks on (\d+)/(\d+)', out)
    sym = '(S) L R = B L; L Df R^m Df R = B Z^m L (m symbolic): OK' in out
    return [(f'Lemma 3.3 against a direct simulation of the limit calculus: {n0[0]} launches at 7 values of G (each at {n0[1]} rational '
             'z) (paper: 169 launches at 7 values of G)', n0 == (169, 2)),
            (f'Lemma 3.1: {n123[0]}; Lemma 3.4 (random rational theta in (0, 1/3), both sides of 1/4, rung and non-rung): {n123[1]}; '
             f'Lemma 3.5: {n123[2]} -- counts of (start, z) pairs, two rational z per start: {n123[0] // 2} starts, {n123[1] // 2} non-rung of them '
             f'counted for Lemma 3.4, {n123[0] // 2 - n123[1] // 2} rung (paper: 400 starts each at two values of z; Lemma 3.4: 257 non-rung '
             'and 143 rung)', n123 == (800, 514, 800)),
            (f'controls fire: the flip with I- in place of I+ fails on {ctrl[0]}/{ctrl[1]}; the Ralston step without the term kappa\' '
             f'fails on {ctrl[2]}/{ctrl[3]} (paper: each control must fail, and does)', ctrl[0] > 0 and ctrl[2] > 0 and ctrl[1] == n123[2]
             and ctrl[3] == n123[1]),
            ('Propositions 3.6 and 3.7 symbolically: L R = B L (one odd digit is B) and L J R^m J R = B Z^m L (one block), m symbolic and '
             'm = 1..5 against the matrices', sym)]


def chk_product(out):
    n = grab(r'class points K = -1, Q <= 60: (\d+)', out)
    c = grab(r'alternating sum of the cells\' exact pairs \(3 rational z\): (\d+)/(\d+)', out)
    a = grab(r'max \|diff\| = ([0-9.e+-]+) over (\d+) points', out, float)
    ct = grab(r'changes V on (\d+)/(\d+) points', out)
    return [(f'Theorem 1: the word (1.5) equals the alternating sum of the cells\' pairs, exactly at three rational z, at {c[0]}/{c[1]} '
             f'class points of scale -1 with Q <= 60 (paper: 139 points)', n == (139,) and c == (139, 139)),
            (f'control: the word without the shift Z^m differs on {ct[0]}/{ct[1]} of them with some c_2i >= 8 (must be all)',
             ct[1] > 0 and ct[0] == ct[1]),
            (f'floating point: the roots of (1.6) and the zeros of the gluing gap gamma at alpha = 0.02, 0.05 agree to {a[0]:.2e} over '
             f'{int(a[1])} points (paper: "to within 4 10^-11")', a[1] == 139 and a[0] < 4e-11)]


def chk_k(out):
    c = grab(r'closed form = direct alternating sum \(all k1, and N\): (\d+)/(\d+) class points', out)
    g = grab(r'\(glue\) roots in e: formula vs designated-pair gap, alpha = 0.02, 0.05: max \|diff\| = ([0-9.e+-]+)', out, float)
    ct = grab(r'CONTROLS fire: no Phi_K on (\d+)/(\d+); no parity term on (\d+)/(\d+)', out)
    s1 = grab(r"\(S1'\) per-cell formula at K = 0, 1, 2: (\d+) launches", out)
    return [(f'Theorem 4.2 (with Phi_K symbolically and the per-cell formula at {s1[0]} launches): the closed form equals the direct '
             f'alternating sum, every k_1 and the number of cells, at {c[0]}/{c[1]} class points of scales 0, 1, 2 with digit sum <= 15 '
             '(paper: 357 points)', c == (357, 357) and '(Phi) Phi_K(-B) = Z - T_K(B + Z): OK' in out),
            (f'controls fire: without Phi_K at {ct[0]}/{ct[1]} (point, z) pairs, without s_A at {ct[2]}/{ct[3]} (only where M is odd)',
             ct[0] > 0 and ct[2] > 0),
            (f'floating point: the roots of the scale-K equation and the zeros of gamma at alpha = 0.02, 0.05 agree to {g[0]:.2e} '
             '(paper: "to within 4 10^-11")', g[0] < 4e-11)]


def chk_e2(out):
    per = grab(r"rows per scale \{-1: (\d+), 0: (\d+), 1: (\d+)\}", out)
    r = grab(r'rows (\d+): \(i\)-\(iii\) hold on (\d+)/(\d+); control fires on (\d+)/(\d+)', out)
    return [(f'Corollary 5.1 against the itinerary-sum e_2 of the correspondence paper: {per[0]} class points of scale -1 with Q <= 40 '
             f'and {per[1] + per[2]} of scales 0, 1 with digit sum <= 13; the three identities hold at {r[1]}/{r[2]} (paper: 79 and 124 '
             'points)', per[0] == 79 and per[1] + per[2] == 124 and r[1] == r[2] == 203),
            (f'control: Lambda(x) replaced by x^3/3 gives a different e_2 at {r[3]}/{r[4]}', r[3] == r[4] == 203),
            ('Remark 3.8 symbolically: J R J . R = R . Z on (U, kappa, K+); control (the flip with K- and K+ swapped) fails',
             'rem:whyZ  JRJ.R = R.Z: True; control (swapped flip) fails: True' in out)]


def chk_oneblock(out):
    ag = grab(r'vs itinerary-sum e2_at: (\d+)/(\d+) agree; control fires (\d+)/(\d+)', out)
    nrows = grab(r'sign criterion: (\d+) rows \(c <= 40\), 0 mismatches', out)
    want = sum(4 * c ** 3 + 50 for c in range(1, 41))
    u = grab(r'rem:unit: V_1\(0\) = \+-1 on (\d+) words \(control: V_0\(0\) = 0 on (\d+)\); P_m extremes V_1\(0\), -V_1\(0\) on (\d+) words',
             out)
    import glue_oneblock as OB                      # f(13), f(17) of the proof (c = 1), recomputed
    f13, f17 = OB.f_sign(1, 13), OB.f_sign(1, 17)
    return [('Corollary 5.2 symbolically in c and m_1: 96 Q^3 e_2 = c[4Q(4Q^2 + 4Q + 7) - P^2(P^2 + 8Q - 3)] + 18Q, mu_10 = -Q',
             'symbolic: 96Q^3 e2 = law identically; mu_10 = -Q' in out),
            (f'against the itinerary sum at {ag[0]}/{ag[1]} points (paper: 16); control B X* frozen at z = 1 fires at {ag[2]}/{ag[3]}',
             ag == (16, 16, 16, 16)),
            (f'the sign criterion at every c <= 40, m_1 < 4c^3 + 50: {nrows[0]} rows (= sum of 4c^3 + 50), 0 mismatches, and the hand '
             f'bounds f(b) > 0 > f(b + 5), f(b + 1) > 0 iff c <= 4; f(13) = {f13}, f(17) = {f17} (paper: f(13) = 702 > 0 > f(17) = -24946)',
             nrows == (want,) and f13 == 702 and f17 == -24946 and 'f(b+1) > 0 iff c <= 4: ok' in out),
            (f'Remark 6.3: V_1(0) = +-1 on every word with n <= 2, c_(2i-1) <= 3, m_i <= 2 ({u[0]} words), P_m with extreme coefficients '
             f'V_1(0), -V_1(0) on {u[2]} words; control V_0(0) in place of V_1(0) is 0 on {u[1]}', u is not None and u[0] == 63
             and u[1] > 0)]


def chk_census(out):
    d = load('glue_census.json')['checks']
    co = d['corners']
    A = d['census']
    return [(f'Remark 2.4 at the corners J <= 7: V_J = [J odd] + sum varpi_lambda at {co["V_closed"]}, and the identity with Theorem '
             f'A(F) at random (alpha, m) to {co["F_identity_max_residual"]} (40 digits)',
             co['V_closed'] == '7/7' and float(co['F_identity_max_residual']) < 1e-30),
            (f'Example 3.9 symbolically: the (ST) identity for every j and m, residuals {co["ST_identity_symbolic_all_j"]} (both parities of '
             f'j); at random (alpha, m), j <= 8, to {co["ST_identity_max_residual"]}',
             co['ST_identity_symbolic_all_j'] == ['0', '0'] and float(co['ST_identity_max_residual']) < 1e-30),
            (f'(not printed in the note; the research census, reported) {A["n"]} finite points q <= 128; every K = -1 class point: '
             f'levels {{0, 1}} and the word = its pair at {A["class_Km1_product_formula"]}', A['n'] == 154
             and A['class_Km1_product_formula'] == '57/57')]


def chk_examples(out):
    """Example 1.1 and the two e_2 statements after Corollary 5.1, recomputed here from the deposited modules (exact)."""
    import sympy as sp
    import glue_product as GP
    import glue_e2 as GE
    from e2_digit_poly import e2_at, G_of
    from fractions import Fraction as Fr
    zs = [Fr(3, 2), Fr(-5, 7), Fr(2, 9)]
    ex = all(GP.V([1, 5], z) == [-2 * z * (z + 2), z * z + 4 * z + 1] for z in zs)
    Vk = GE.word_m1([1, 5]); G = G_of(-1, [1, 5])
    s1, sk, e2 = GE.e2_from(Vk, G)
    # the root of the linear term of T(e alpha, alpha): -1 - 2 sum v (k e + 2l) = 0
    e = sp.Symbol('e')
    lin = -1 - 2 * sum(int(v) * (k * e + 2 * l) for k, P in Vk.items() for (l,), v in sp.Poly(P, GE.z).terms())
    eroot = sp.solve(lin, e)[0]
    ref = e2_at(-1, [1, 5])['e2']
    st = []
    for j in range(2, 9):
        Vj = GE.word_m1([j - 1, 1]); Gj = G_of(-1, [j - 1, 1])
        st.append(GE.e2_from(Vj, Gj)[2] == Fr((4 * j * j - 1) * (2 * j * j + 1), 48 * j ** 3) == e2_at(-1, [j - 1, 1])['e2'])
    return [(f'Example 1.1: theta* = [0; 1, 5] = 5/6, G* = {G}; V = fZf(0) = (-2z(z + 2), z^2 + 4z + 1) at three rational z: {ex}; the '
             f'linear term {sp.expand(lin)} vanishes at e = {eroot} (paper: G* = 7/24; e -> 7/12)',
             G == Fr(7, 24) and ex and eroot == sp.Rational(7, 12)),
            (f'after Corollary 5.1: at 5/6 sum v_kl k = {sk}, e_2 = {e2} (= the itinerary sum {ref}) (paper: V_1(1) = 6, e_2 = 1279/10368)',
             sk == 6 and e2 == ref == Fr(1279, 10368)),
            (f'the row 1/j, j = 2..8: Corollary 5.1 returns (4j^2 - 1)(2j^2 + 1)/(48j^3) (= the itinerary sum) at {sum(st)}/{len(st)}',
             all(st))]


def chk_fig_tiling(out):
    m = re.search(r'G\* = (\S+), cells \[([\d, ]+)\]; gap at e\*\+(\S+) = (\S+) = \+-T \((\S+)\)', out)
    G, cells, dl = m.group(1), m.group(2), m.group(3)
    return [(f'Figure 1: G* = {G} (theta* = 1/4), {len(cells.split(","))} cells ({cells} hits), drawn at e* and e* + {dl}; asserted: the '
             'telescoped ends meet s = 0 at e*, and the gap at e* + delta equals |T| from the word (paper: theta* = 1/4, G* = 7/16, '
             'e* + 0.004)', G == '7/16' and Fraction(dl) == Fraction(4, 1000))]


def chk_fig_copy(out):
    m = re.search(r"G\* = (\S+), theta\* = (\S+), zeta = (\S+); G'' = (\S+); rungs and copy verified, control fires (\d+)/(\d+)", out)
    G, th, ze, G2, a, b = m.groups()
    th2 = 2 - 4 * Fraction(G2)
    return [(f'Figure 3: theta* = {th} (G* = {G}), zeta = {ze}, G\'\' = {G2} (theta\'\' = {th2}); the rung and the copied cells with '
             f'pairs B Z times those of G\'\', exact; control: without Z^(m_1) wrong at {a}/{b} (paper: theta* = 13/16, zeta = 3/16, '
             'theta\'\' = 1/3, B^(c_1) Z^(m_1) = BZ)', th == '13/16' and ze == '3/16' and th2 == Fraction(1, 3) and a == b and int(b) > 0)]


def steps():
    return [('glue_proof.py', [], '(S) L R = B L', chk_proof),
            ('glue_product.py', ['60'], 'CONTROL (no z^(m+1) shift)', chk_product),
            ('glue_k.py', ['15'], '(glue) roots in e', chk_k),
            ('glue_census.py', [], 'wrote data/glue_census.json', chk_census),
            ('glue_e2.py', [], 'rem:whyZ', chk_e2),
            ('glue_oneblock.py', [], 'rem:unit', chk_oneblock),
            ('Example 1.1 and the e_2 values after Corollary 5.1 (recomputed in the runner)', None, None, chk_examples),
            ('glue_bz_geometry.py', [], 'all asserts passed', None),
            ('glue_fig_tiling.py', [], '= +-T', chk_fig_tiling),
            ('glue_fig_copy.py', [], 'rungs and copy verified', chk_fig_copy)]


def main():
    sys.path.insert(0, HERE)
    bad = []
    t_all = time.time()
    for script, args, verdict, post in steps():
        if args is None:                                  # computed in the runner: no script is run
            print(f'=== {script}', flush=True)
            t0 = time.time()
            res = post('')
            for label, c in res:
                print(f'  [{"ok" if c else "FAIL"}] {label}', flush=True)
                if not c:
                    bad.append(label)
            print(f'  ({time.time() - t0:.0f} s)', flush=True)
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
        try:
            res = post(p.stdout) if post else []
        except Exception as exc:                          # an unparsable output is a failure, not a crash
            res = [(f'post-check raised {exc!r}', False)]
        for label, c in res:
            print(f'  [{"ok" if c else "FAIL"}] {label}', flush=True)
            if not c:
                bad.append(label)
    print(f'total {time.time() - t_all:.0f} s')
    print('ALL OK' if not bad else f'FAILED: {bad}')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
