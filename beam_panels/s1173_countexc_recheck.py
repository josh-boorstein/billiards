"""[Deposit] CNT, Remark rem:countexc (the sharpness scan, the drops, the y_k words, the collision identity) and Section 6 items 3-4.
Run by run_count.py. Paper: CNT = "Perpendicular beams in right triangles: for all but countably many acute angles between pi/(2m
+ 2) and pi/(2m + 1), exactly m beams stay in the first pair of levels" (in preparation).
Research name: probes/s1173_countexc_recheck.py, copied verbatim except the import of _setup and this paragraph.

s1173 keeper (tgcount deposit): items 3 and 4 of tgcount's Section `app:computer` in ONE program -- the sharpness scan of
Remark `rem:countexc` (distinct values, capped cut orbits escalated, each drop classified, trapped set re-checked) and the y_k
words (exact block powers, the block displacement d, the collision identity symbolically).

Replaces, for the deposit, s1171_lowdeg_scan.py (no de-duplication by value: 337/163/94 angle KEYS, 8/4/2 drops), the
hand-merged 'recheck' key of s1172_countexc_classify.py (from data/scratch/s1172/{cut,trap}_recheck.py, which re-checked the
trapped set at 3 of the 7 drop values only) and that keeper's block_form() (mis-splits B^k; the words were read by eye) and its
symbolic identity (run inline, unrecorded).

PRE-REGISTERED (s1173).
(1) Scan: the angle set of s1171_lowdeg_scan.py, DE-DUPLICATED by value of cos 2alpha (30 digits); the cut count of
    Proposition prop:cutcount(2) at cap 2e4; only the CAPPED cut orbits continue, from their saved state, to 5e5 (row and
    step level: nothing resolved at 2e4 is re-traced). Prediction (printed): 275, 132, 74 distinct values at m = 3, 4, 5; final
    drops 3, 2, 0; the m = 5 cuts reach I at 55141 and 69325 steps. Could fail: the printed numbers came from a by-hand dedup.
(2) Each drop: how each cut orbit ends; trapped set = grid points of L x {O} whose BACKWARD orbit misses I within 3000 steps
    (grid 1000), re-checked within 5e4 steps on a grid of 101. NOT 100: at (4+2sqrt6)/11 (e = 1.9995, I only 5e-4 wide at the
    end of L) the 100-point midpoint grid is RESONANT -- 100% "trapped" at any cap, against 0.67 on grids of 101, 300, 500, 1000
    (data/scratch/s1173/deposit/trap_grid.py); s1172's recorded recheck 1.0 there was that artefact (not printed). Prediction:
    7/10, (sqrt13-1)/4, sqrt10/4 a cut-cut connection + periodic interval; (3sqrt3-1)/6 u2 self-connected, nothing trapped;
    (4+2sqrt6)/11 periodic interval of period 8104, two cut orbits unresolved at 5e5.
(3) y_k, k = 1..12 (m = 4): u1's backward word == (O1E2O1E1O0E1)^k exactly, u3's == (E1O0E1O1E2O1)^k, both colliding at step
    6k + 1; u0 enters I; one period of the periodic interval == (E1O0E1O1E2O1)^k E2O1 up to rotation, period 6k + 2; the point
    after j blocks of u1's orbit is u1 + j d, d := 2u0 + 3u1 - u2 - 3u3 - u4 (to 1e-25). Symbolic (sympy, k and y free):
    k d + u1 - u3 = -2(y + 1)(k(8y^3 + 8y^2 - 6y - 4) + 4y^2 - 2y - 1), u_n = 1 + 2 sum_{i=1..n} T_i(y).
CONTROL (must fire): at the generic (m, e) = (4, 1.4) the same walk sends u1 and u3 into I (no collision) and the trapped set
    is empty; the identity with the cubic's constant term changed by 1 is NOT zero.
PRIOR ART: s1171_lowdeg_scan.py, s1172_countexc_classify.py (A: fates at the 7 drops; B: collision steps, periods) ->
  this program re-derives both with the fixes above; cf_width_laws.md §s680b (G_n at a1 = 4: period 6n + 2) -> consistent.
DATA: data/s1171_lowdeg_scan.json, data/s1172_countexc_classify.json (superseded for items 3-4); data_index.py --grep trapped -> none.
Output: data/s1173_countexc_recheck.json.  Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1173_countexc_recheck.py
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import json
import math
import time

import mpmath as mp
import sympy as sp

from s1171_countexc import System, y_k, TOL

mp.mp.dps = 40
CAP0, CAP1 = 20000, 500000
B = 'O1E2O1E1O0E1'
BREV = 'E1O0E1O1E2O1'


def back_step(S, q, st):
    """Inverse step of F with the label of the window reflected in, or None at a partition point (= s1172_countexc_classify.back_step,
    inlined so that this program does not need that keeper)."""
    if st == 'E':
        i, c = S._win(S.O, q)
        return None if i is None else (c - q, 'O', 'O%d' % i)
    if S.u[S.m] + TOL < q < S.u[0] - TOL:
        return (q, 'E', 'R')
    i, c = S._win(S.E, q)
    return None if i is None else (c - q, 'E', 'E%d' % (i + 1))


def cuts(S):
    return [(S.u[n], 'O', 'u%d' % n) for n in range(S.j + 1, S.m)] + [(S.u[n], 'E', 'u%d' % n) for n in range(0, S.j)]


def walk(S, state, cap, keep_word=False):
    """Backward cut orbit from a saved state {z, st, q, s, n, word}; returns the state with 'fate' set ('cap' if unresolved)."""
    z, st, q, s, n = state['z'], state['st'], state['q'], state['s'], state['n']
    word = state.get('word') if keep_word else None
    fate, hit = 'cap', None
    while n < cap:
        n += 1
        r = back_step(S, q, s)
        if r is None:
            h = [k for k in range(-1, S.m + 1) if abs(q - S.u[k]) < TOL]
            fate, hit = 'partition point', ('u%d' % h[0] if h else '?')
            break
        q, s, lab = r
        if word is not None:
            word.append(lab)
        if S.in_I(q, s):
            fate = 'boundary'
            break
        if s == st and abs(q - z) < TOL:
            fate = 'periodic'
            break
    return dict(state, q=q, s=s, n=n, fate=fate, hit=hit, word=word)


def fates(S, keep_word=False):
    out = []
    for z, st, name in cuts(S):
        f = walk(S, dict(z=z, st=st, q=z, s=st, n=0, word=[] if keep_word else None), CAP0, keep_word)
        f['cut'], f['cap'] = name, CAP0
        out.append(f)
    return out


def escalate(S, fs):
    for i, f in enumerate(fs):
        if f['fate'] == 'cap':                               # only the capped orbits, resumed from their state
            g = walk(S, f, CAP1)
            g['cut'], g['cap'], g['runs'] = f['cut'], CAP1, [(CAP0, 'cap'), (CAP1, g['fate'])]
            fs[i] = g
    return fs


def count(fs):
    return 1 + sum(f['fate'] == 'boundary' for f in fs)


def trapped(S, N, cap):
    bad = []
    for i in range(N):
        p0 = S.lo + (S.hi - S.lo) * (i + mp.mpf('0.5')) / N
        q, s, hit = p0, 'O', False
        for _ in range(cap):
            if S.in_I(q, s):
                hit = True
                break
            r = S.Finv(q, s)
            if r is None:
                hit = True
                break
            q, s = r
            if s == 'O' and abs(q - p0) < TOL:
                break
        if not hit:
            bad.append(p0)
    period = None
    if bad:
        p0 = p = bad[len(bad) // 2]
        st, n = 'O', 0
        while n <= 100000:
            p, st, _ = S.F(p, st)
            n += 1
            if st == 'O' and abs(p - p0) < TOL:
                period = n
                break
    return {'N': N, 'cap': cap, 'fraction': len(bad) / N, 'period': period}


def angles(m):
    lo, hi = math.cos(2 * math.pi / (2 * m + 1)), math.cos(2 * math.pi / (2 * m + 2))
    keys = set()
    for r in range(2, 41):
        for p in range(1, r):
            if lo + 1e-9 < p / r < hi - 1e-9:
                keys.add(('Q', p, 0, 1, r))
    for d in (2, 3, 5, 6, 7, 10, 11, 13):
        for r in range(1, 13):
            for p in range(-12, 13):
                for q in (-3, -2, -1, 1, 2, 3):
                    if lo + 1e-9 < (p + q * math.sqrt(d)) / r < hi - 1e-9:
                        keys.add(('Q2', p, q, d, r))
    vals = {}
    for kind, p, q, d, r in sorted(keys, key=lambda t: (t[4], abs(t[1]) + abs(t[2]), t)):   # simplest representative first
        y = (mp.mpf(p) + q * mp.sqrt(d)) / r if kind == 'Q2' else mp.mpf(p) / r
        vals.setdefault(mp.nstr(y, 30), (y, name_of(kind, p, q, d, r)))
    return len(keys), list(vals.values())


def name_of(kind, p, q, d, r):
    if kind == 'Q':
        return f'{p}/{r}'
    rt = ('' if abs(q) == 1 else str(abs(q))) + f'sqrt{d}'
    num = (f'{p}' + ('+' if q > 0 else '-') + rt) if p else (('-' if q < 0 else '') + rt)
    return f'({num})/{r}' if (p and r != 1) else (num if r == 1 else f'{num}/{r}')


def fdesc(f):
    return f"{f['cut']}:{f['fate']}{'(' + f['hit'] + ')' if f['hit'] else ''}@{f['n']}"


def part1_2():
    res = {}
    for m in (3, 4, 5):
        t = time.time()
        nkeys, vals = angles(m)
        rows = []
        for y, name in vals:
            S = System(m, mp.acos(y) / 2)
            fs = fates(S)
            c0 = count(fs)
            capped = any(f['fate'] == 'cap' for f in fs)
            if c0 == m and not capped:
                continue
            fs = escalate(S, fs) if capped else fs
            e = float(mp.pi / (mp.acos(y) / 2) - 2 * m)
            row = {'cos2a': name, 'e': e, 'count_cap2e4': c0, 'count': count(fs), 'cuts': [fdesc(f) for f in fs],
                   'runs': {f['cut']: f.get('runs') for f in fs if f.get('runs')}}
            if row['count'] != m or capped:
                row['trapped_3000_N1000'] = trapped(S, 1000, 3000)
                row['trapped_5e4_N101'] = trapped(S, 101, 50000)
            rows.append(row)
            print(f"  m={m} {name:20s} e={e:.5f} count {c0} -> {row['count']}  " + ', '.join(row['cuts']) +
                  (f"  trapped {row['trapped_3000_N1000']['fraction']:.3f}/{row['trapped_5e4_N101']['fraction']:.3f}"
                   f" period {row['trapped_3000_N1000']['period']}" if 'trapped_3000_N1000' in row else ''), flush=True)
        drops = [r for r in rows if r['count'] != m]
        res[m] = {'angle_keys': nkeys, 'distinct_values': len(vals), 'rows': rows, 'drops': len(drops)}
        print(f"SCAN m={m}: {nkeys} angle keys, {len(vals)} distinct values of cos 2alpha, count drops at {len(drops)}: "
              f"{[r['cos2a'] for r in drops]}  ({time.time() - t:.0f} s)", flush=True)
    return res


def fwd_word(S, p, st, n):
    w = []
    for _ in range(n):
        p, st, lab = S.F(p, st)
        w.append(''.join(str(x) for x in lab))
    return ''.join(w)


def canon(w):
    t = [w[i:i + 2] for i in range(0, len(w), 2)]
    return min(''.join(t[i:] + t[:i]) for i in range(len(t)))


def part3():
    out, ok = {}, True
    for k in range(1, 13):
        S = System(4, mp.acos(y_k(k)) / 2)
        fs = {f['cut']: f for f in fates(S, keep_word=True)}
        u = S.u
        d = 2 * u[0] + 3 * u[1] - u[2] - 3 * u[3] - u[4]
        w1, w3 = ''.join(fs['u1']['word']), ''.join(fs['u3']['word'])
        # the point after j blocks of u1's orbit
        q, s, blk = u[1], 'E', 0.0
        for n in range(1, 6 * k + 1):
            q, s, _ = back_step(S, q, s)
            if n % 6 == 0:
                blk = max(blk, float(abs(q - (u[1] + (n // 6) * d))))
        tr = trapped(S, 400, 1000)
        p0 = None
        for i in range(400):
            p = S.lo + (S.hi - S.lo) * (i + mp.mpf('0.5')) / 400
            qq, ss, good = p, 'O', True
            for _ in range(1000):
                if S.in_I(qq, ss):
                    good = False
                    break
                r = S.Finv(qq, ss)
                if r is None:
                    good = False
                    break
                qq, ss = r
                if ss == 'O' and abs(qq - p) < TOL:
                    break
            if good:
                p0 = p
                break
        pw = fwd_word(S, p0, 'O', tr['period']) if p0 is not None and tr['period'] else ''
        row = {'u1_word_is_Bk': w1 == B * k, 'u3_word_is_Brev_k': w3 == BREV * k,
               'u1': fdesc(fs['u1']), 'u3': fdesc(fs['u3']), 'u0': fdesc(fs['u0']),
               'collide_6k1': fs['u1']['n'] == fs['u3']['n'] == 6 * k + 1 and fs['u1']['hit'] == 'u3' and fs['u3']['hit'] == 'u1',
               'u0_enters_I': fs['u0']['fate'] == 'boundary', 'cells': count(list(fs.values())),
               'period': tr['period'], 'period_6k2': tr['period'] == 6 * k + 2,
               'periodic_word_ok': bool(pw) and canon(pw) == canon(BREV * k + 'E2O1'), 'block_disp_err': blk}
        good = (row['u1_word_is_Bk'] and row['u3_word_is_Brev_k'] and row['collide_6k1'] and row['u0_enters_I'] and
                row['cells'] == 2 and row['period_6k2'] and row['periodic_word_ok'] and blk < 1e-25)
        ok &= good
        out[k] = row
        print(f"  k={k:2d} u1 word = B^k {row['u1_word_is_Bk']}, u3 = rev^k {row['u3_word_is_Brev_k']}, collide at 6k+1 "
              f"{row['collide_6k1']}, u0 enters I {row['u0_enters_I']}, cells {row['cells']}, period {tr['period']} (= 6k+2 "
              f"{row['period_6k2']}), periodic word ok {row['periodic_word_ok']}, |q_6j - u1 - j d| <= {blk:.1e}", flush=True)
    print(f"WORDS k=1..12: {'ALL OK' if ok else 'FAIL'}")
    # symbolic identity, k and y free
    y, kk = sp.symbols('y k')
    un = [1 + 2 * sum(sp.chebyshevt(i, y) for i in range(1, n + 1)) for n in range(5)]
    dd = 2 * un[0] + 3 * un[1] - un[2] - 3 * un[3] - un[4]
    cubic = kk * (8 * y**3 + 8 * y**2 - 6 * y - 4) + 4 * y**2 - 2 * y - 1
    lhs = kk * dd + un[1] - un[3]
    ident = sp.expand(lhs + 2 * (y + 1) * cubic) == 0
    ctrl = sp.expand(lhs + 2 * (y + 1) * (cubic + 1)) != 0
    print(f"IDENTITY k d + u1 - u3 = -2(y+1)(k(8y^3+8y^2-6y-4)+4y^2-2y-1) (sympy, k, y free): {ident}; "
          f"control (constant term +1) nonzero: {ctrl}")
    return {'k': out, 'words_ok': ok, 'identity': ident, 'identity_control_fires': ctrl}


def control():
    m, e = 4, 1.4
    S = System(m, mp.pi / (2 * m + e))
    fs = {f['cut']: f for f in fates(S)}
    tr = trapped(S, 101, 3000)
    fired = fs['u1']['fate'] == 'boundary' and fs['u3']['fate'] == 'boundary' and tr['fraction'] == 0 and count(list(fs.values())) == m
    print(f"CONTROL (m, e) = (4, 1.4): {', '.join(fdesc(f) for f in fs.values())}; cells {count(list(fs.values()))}; "
          f"trapped {tr['fraction']:.3f} -> {'fires (no collision, nothing trapped, m cells)' if fired else 'DID NOT FIRE'}")
    return {'cuts': [fdesc(f) for f in fs.values()], 'trapped': tr, 'fires': fired}


if __name__ == '__main__':
    t0 = time.time()
    res = {'scan': part1_2(), 'words': part3(), 'control': control()}
    json.dump(res, open('data/s1173_countexc_recheck.json', 'w'), indent=1, default=str)
    print(f'-> data/s1173_countexc_recheck.json  ({time.time() - t0:.0f} s)')
