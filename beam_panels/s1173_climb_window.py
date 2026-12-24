"""[Deposit] TGT, Section 1 *What is not proved* (2) and Remark 8.2 (iii) (climbing cells: one window measured only; faces turn). Run
by run_tgt.py. Paper: TGT = "Perpendicular beams in right triangles: above G = 1/4, every staying cell of the limit map has a
closed-form region in each panel, non-empty exactly from a threshold panel on" (in preparation).
Research name: probes/s1173_climb_window.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any) and this paragraph.

s1173 keeper (tgt deposit): climbing cells -- the one-window property is only MEASURED, and their faces can turn on the arc.

Supports tgt (tex/tgt/tgt.tex): Section 1, *What is not proved* item (2) ("Climbing cells ... their one-window property is only
measured") and Remark rem:Pnot (iii) ("For climbing cells ... the one-window property of Theorems thm:window, thm:pwindow is measured
only: their faces can turn on the arc"). Ledger home: general_triangles.md §s1150 (2) (a)-(d).
Research source: data/scratch/s1150/{climb_window,climb_window_deep,face_turns,face_signs,face_mono}.py (s1150 first look), merged
here unchanged in substance (same region formula, grids, seeds and samples); the scratch files are not needed.

PRE-REGISTERED (s1173, promotion of a scratch run): reproduce §s1150 (2):
  (a) the panel-m G-slice of a T_G cell's exact finite region ([TG-BRIDGE] closed form; alive = admissible 2|c_k| + 1 < m + G for
      all k and hi > lo; 20 000-point G-grid on (0, 1)) is ONE interval on 6 709/6 709 alive rows (500 random T_G cells, seed 7,
      n >= 2 steps, 247 leaving the first pair; m = m0 .. m0 + 11, 2m0, 4m0, 8m0, m0 the admissibility threshold); deep stratum
      n >= 30 (120 cells, seed 21, 64 leaving the first pair): 1 663/1 663;
      SEEDS (s1173, disclosed): the s1150 scratch's default seed 11501 reproduces its run 1 (60 cells, 791/791) but not the ledger's
      500-cell and deep runs, whose seed arguments were not recorded (with 11501: 6 717/6 717, 248 leaving; deep 1 569/1 569, 73
      leaving). Seeds were found by matching the cheap 'leaving the first pair' count, then the alive-row count: main 7 (4 also
      gives 247 leaving, but 6 689 rows); deep 21 (11 also gives 64 leaving, but 1 634 rows). Either way no row splits.
  (b) face by face (hi_j - lo_k, box and sign clips included, on the admissible run containing G0): 0/281 724 faces change sign
      more than once (150 cells, seed 3, n <= 40, m in {m0, m0 + 1, m0 + 3, 2m0});
  (c) sin(pi x/2) * face is NON-monotone in G on 666/193 365 faces (120 cells, seed 9, m in {m0, m0 + 1, 2m0}), none changing sign;
  (d) DESCRIPTIVE only: term by term, the faces whose terms push in both directions (§s1150 (2)(d) printed 15 690/419 850 with
      arguments that were not recorded; here 150 cells, seed 3 -- the count is reported, not compared).
  Could come out otherwise: (a) a split slice (two runs) on any row; (b) a face crossing zero twice; (c) shows a face CAN turn.
CONTROL (added s1173; the scratch had none on (a)): the run counter is fed the UNION of two different cells' alive masks at a common
  panel (cells 2i, 2i + 1 of the main sample, i < 60, m = max of their thresholds); where the two slices are disjoint it must
  report 2 runs -- it must fire on at least one pair, else the one-interval count in (a) is not evidence.
PRIOR ART: general_triangles.md §s1150 (2) (the scratch measurement this reproduces); probes/s1150_window_interval.py is the keeper of
  the PROVED [WIN-INTERVAL] for tree and partner cells, not climbers; rulings.py --grep climb -> [CPRIME-064] (climbers do not
  transfer in T_G), nothing on the one-window count.
DATA: data_index.py --grep climb -> none; scratch climb_multi.json / climb_multi_deep.json are empty lists (no split rows).
Output: data/s1173_climb_window.json.
Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1173_climb_window.py [scale]   (scale 1 = the full samples, ~6 min;
  scale < 1 shrinks every sample proportionally, for a quick look)
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import json
import random
import sys
import time
from collections import Counter, defaultdict

import numpy as np

from s666_bridge import limit_word

OUT = 'data/s1173_climb_window.json'
SEED_MAIN, SEED_DEEP = 7, 21


# ---------------------------------------------------------------- (a) the region's G-slice ([TG-BRIDGE] closed form)
def region(Gs, m, n, sg, ci, mp):
    x = 1.0 / (m + Gs); a = np.pi * x / 2; sa = np.sin(a); ca = np.cos(a)
    lo = np.zeros_like(Gs); hi = np.ones_like(Gs); D = np.zeros_like(Gs); adm = np.ones(Gs.shape, bool)
    for k in range(n + 1):
        c = ci[k] + mp[k] * Gs; adm &= 2 * np.abs(c) + 1 < m + Gs
        L = np.sin(np.pi * x * (c - .5)); R = np.sin(np.pi * x * (c + .5))
        if sg[k] > 0:
            L = np.maximum(L, 0)
        else:
            R = np.minimum(R, 0)
        lo = np.maximum(lo, (L - D) / sa); hi = np.minimum(hi, (R - D) / sa); D = D - 2 * ca * np.sin(np.pi * x * c)
    return lo, hi, adm


def runs(b):
    b = b.astype(int)
    return int(b[0]) + int(np.sum(np.diff(b) == 1))


def threshold(n, ci, mp, G0):
    M = max(abs(ci[k] + mp[k] * G0) for k in range(n + 1))
    return int(2 * M + 1 - G0) + 1


def climb(NC, seed, nmin, keep=False):
    rng = random.Random(seed)
    N = 20000; Gs = 0.00005 + 0.9999 * (np.arange(N) + .5) / N
    rows = tot = cells = deep = 0; multi = []; kept = []
    while cells < NC:
        G0 = rng.uniform(0.02, 0.98); s0 = rng.uniform(0.001, 0.999)
        n, ok, sg, ci, mp, gam = limit_word(G0, s0, 10 ** 9, 400)
        if not ok or n < nmin:
            continue
        cells += 1; m0 = threshold(n, ci, mp, G0)
        deep += any(mp[k] not in (0, 1, -1) for k in range(n + 1))
        if keep:
            kept.append((n, sg, ci, mp, m0))
        for m in sorted(set([m0 + d for d in range(0, 12)] + [2 * m0, 4 * m0, 8 * m0])):
            lo, hi, adm = region(Gs, m, n, sg, ci, mp); alive = adm & (hi - lo > 1e-12); tot += 1
            if alive.any():
                rows += 1; r = runs(alive)
                if r > 1:
                    idx = np.where(np.diff(alive.astype(int)) != 0)[0]
                    multi.append(dict(G0=G0, s0=s0, n=int(n), m=m, runs=r, edges=[round(float(Gs[i]), 6) for i in idx][:8]))
    res = dict(cells=cells, leaving_first_pair=deep, panel_rows=tot, alive_rows=rows, multi=len(multi), multi_rows=multi[:20])
    return res, (kept, Gs)


def control_union(kept, Gs, npairs):
    """Feed the run counter the union of two cells' alive masks at a common panel: disjoint slices must give 2 runs."""
    fired = tested = 0
    for i in range(min(npairs, len(kept) // 2)):
        (n1, sg1, ci1, mp1, a1), (n2, sg2, ci2, mp2, a2) = kept[2 * i], kept[2 * i + 1]
        m = max(a1, a2)
        lo1, hi1, ad1 = region(Gs, m, n1, sg1, ci1, mp1); lo2, hi2, ad2 = region(Gs, m, n2, sg2, ci2, mp2)
        al1 = ad1 & (hi1 - lo1 > 1e-12); al2 = ad2 & (hi2 - lo2 > 1e-12)
        if not (al1.any() and al2.any()):
            continue
        tested += 1
        if not (al1 & al2).any():                      # disjoint slices -> the union must show two runs
            fired += runs(al1 | al2) >= 2
    return dict(pairs_tested=tested, pairs_two_runs=fired, fires=fired > 0)


# ---------------------------------------------------------------- (b), (c) faces
def cands(Gs, m, n, sg, ci, mp):
    x = 1.0 / (m + Gs); a = np.pi * x / 2; sa = np.sin(a); ca = np.cos(a); D = np.zeros_like(Gs); adm = np.ones(Gs.shape, bool)
    Lo = [np.zeros_like(Gs)]; Hi = [np.ones_like(Gs)]
    for k in range(n + 1):
        c = ci[k] + mp[k] * Gs; adm &= 2 * np.abs(c) + 1 < m + Gs
        L = np.sin(np.pi * x * (c - .5)); R = np.sin(np.pi * x * (c + .5))
        if sg[k] > 0:
            Lo += [(L - D) / sa, -D / sa]; Hi += [(R - D) / sa]
        else:
            Lo += [(L - D) / sa]; Hi += [(R - D) / sa, -D / sa]
        D = D - 2 * ca * np.sin(np.pi * x * c)
    return Lo, Hi, adm


def nch(a):
    s = np.sign(a); s = s[s != 0]
    return int(np.sum(s[1:] != s[:-1]))


def adm_run(adm, i0, N):
    a = b = i0
    while a > 0 and adm[a - 1]:
        a -= 1
    while b < N - 1 and adm[b + 1]:
        b += 1
    return a, b


def face_turns(NC=150, seed=3):
    rng = random.Random(seed); N = 6000; Gs = 0.0001 + 0.9998 * (np.arange(N) + .5) / N
    faces = turn = rowsw = rows = cells = 0
    while cells < NC:
        G0 = rng.uniform(0.02, 0.98); s0 = rng.uniform(0.001, 0.999)
        n, ok, sg, ci, mp, gam = limit_word(G0, s0, 10 ** 9, 60)
        if not ok or n < 2 or n > 40:
            continue
        cells += 1; m0 = threshold(n, ci, mp, G0)
        for m in (m0, m0 + 1, m0 + 3, 2 * m0):
            Lo, Hi, adm = cands(Gs, m, n, sg, ci, mp)
            if not adm.any():
                continue
            rows += 1; had = False
            i0 = int(np.argmin(abs(Gs - G0)))
            if not adm[i0]:
                continue
            a, b = adm_run(adm, i0, N)
            for lo in Lo:
                for hi in Hi:
                    faces += 1
                    if nch((hi - lo)[a:b + 1]) > 1:
                        turn += 1; had = True
            rowsw += had
    return dict(cells=cells, rows=rows, faces=faces, faces_two_sign_changes=turn, rows_with_such_face=rowsw)


def face_mono(NC=120, seed=9):
    rng = random.Random(seed); N = 3000; Gs = 0.0001 + 0.9998 * (np.arange(N) + .5) / N
    faces = nonmono = nonmono_zero = cells = 0
    while cells < NC:
        G0 = rng.uniform(0.02, 0.98); s0 = rng.uniform(0.001, 0.999)
        n, ok, sg, ci, mp, gam = limit_word(G0, s0, 10 ** 9, 60)
        if not ok or n < 2 or n > 40:
            continue
        cells += 1; m0 = threshold(n, ci, mp, G0)
        for m in (m0, m0 + 1, 2 * m0):
            Lo, Hi, adm = cands(Gs, m, n, sg, ci, mp); i0 = int(np.argmin(abs(Gs - G0)))
            if not adm[i0]:
                continue
            a, b = adm_run(adm, i0, N)
            sa = np.sin(np.pi / (2 * (m + Gs[a:b + 1])))
            for lo in Lo:
                for hi in Hi:
                    d = (hi - lo)[a:b + 1] * sa; faces += 1; dd = np.diff(d)
                    if np.any(dd > 1e-13) and np.any(dd < -1e-13):
                        nonmono += 1; nonmono_zero += bool(np.any(d > 0) and np.any(d < 0))
    return dict(cells=cells, faces=faces, nonmonotone=nonmono, nonmonotone_and_sign_change=nonmono_zero)


# ---------------------------------------------------------------- (d) term directions (descriptive)
def sym_cands(n, sg, ci, mp):
    """candidate = dict (ci, mp, 2*sh) -> coef, representing sin(pi x/2) * candidate; box hi = sin(pi x/2) = term (0,0,+1)."""
    Lo = [{}]; Hi = [{(0, 0, 1): 1}]; D = defaultdict(int)

    def minus_D(base):
        out = defaultdict(int, base)
        for t, v in D.items():
            out[t] -= v
        return dict(out)
    for k in range(n + 1):
        Lk = {(ci[k], mp[k], -1): 1}; Rk = {(ci[k], mp[k], 1): 1}
        if sg[k] > 0:
            Lo += [minus_D(Lk), minus_D({})]; Hi += [minus_D(Rk)]
        else:
            Lo += [minus_D(Lk)]; Hi += [minus_D(Rk), minus_D({})]
        D[(ci[k], mp[k], 1)] -= 1; D[(ci[k], mp[k], -1)] -= 1
    return Lo, Hi


def push(face, m):
    s = set()
    for (c, p, sh2), v in face.items():
        if v == 0:
            continue
        N2 = 2 * c + sh2 - 2 * p * m; s.add((v > 0) == (N2 < 0))
    return s


def face_signs(NC=150, seed=3):
    rng = random.Random(seed); st = Counter(); cells = 0
    while cells < NC:
        G0 = rng.uniform(0.02, 0.98); s0 = rng.uniform(0.001, 0.999)
        n, ok, sg, ci, mp, gam = limit_word(G0, s0, 10 ** 9, 80)
        if not ok or n < 2:
            continue
        cells += 1; ci = [int(v) for v in ci[:n + 1]]; mp = [int(v) for v in mp[:n + 1]]
        m0 = threshold(n, ci, mp, G0)
        Lo, Hi = sym_cands(n, sg, ci, mp)
        for m in (m0, m0 + 1, 2 * m0):
            for lo in Lo:
                for hi in Hi:
                    f = defaultdict(int, hi)
                    for t, v in lo.items():
                        f[t] -= v
                    st[len(push(f, m))] += 1
    return dict(cells=cells, faces=sum(st.values()), mixed_directions=st[2])


if __name__ == '__main__':
    sc = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    n_ = lambda k: max(2, int(round(k * sc)))
    t0 = time.time(); out = dict(scale=sc, secs={})
    out['a_main'], (kept, Gs) = climb(n_(500), SEED_MAIN, 2, keep=True); out['secs']['a_main'] = round(time.time() - t0, 1)
    a = out['a_main']
    print(f"(a) {a['cells']} random T_G cells (seed {SEED_MAIN}, n >= 2), {a['leaving_first_pair']} leaving the first pair: G-slice ONE "
          f"interval on {a['alive_rows'] - a['multi']}/{a['alive_rows']} alive rows ({a['panel_rows']} panel rows)", flush=True)
    t = time.time(); out['control'] = control_union(kept, Gs, 60); out['secs']['control'] = round(time.time() - t, 1)
    c = out['control']
    print(f"CONTROL union of two cells' slices: {c['pairs_two_runs']} of {c['pairs_tested']} pairs give two runs "
          f"({'fires' if c['fires'] else 'DOES NOT FIRE'})", flush=True)
    t = time.time(); out['a_deep'], _ = climb(n_(120), SEED_DEEP, 30); out['secs']['a_deep'] = round(time.time() - t, 1)
    d = out['a_deep']
    print(f"(a) deep stratum n >= 30: {d['cells']} cells, {d['leaving_first_pair']} leaving the first pair: ONE interval on "
          f"{d['alive_rows'] - d['multi']}/{d['alive_rows']} alive rows", flush=True)
    t = time.time(); out['b'] = face_turns(n_(150)); out['secs']['b'] = round(time.time() - t, 1)
    b = out['b']
    print(f"(b) {b['cells']} cells, {b['rows']} rows: {b['faces_two_sign_changes']}/{b['faces']} faces change sign more than once",
          flush=True)
    t = time.time(); out['c'] = face_mono(n_(120)); out['secs']['c'] = round(time.time() - t, 1)
    c3 = out['c']
    print(f"(c) {c3['cells']} cells: sin(pi x/2)*face non-monotone in G on {c3['nonmonotone']}/{c3['faces']} faces, of which "
          f"{c3['nonmonotone_and_sign_change']} change sign", flush=True)
    t = time.time(); out['d'] = face_signs(n_(150)); out['secs']['d'] = round(time.time() - t, 1)
    print(f"(d) descriptive: {out['d']['mixed_directions']}/{out['d']['faces']} faces mix term directions ({out['d']['cells']} cells)")
    ok = (a['multi'] == 0 and d['multi'] == 0 and b['faces_two_sign_changes'] == 0 and c3['nonmonotone'] > 0
          and c3['nonmonotone_and_sign_change'] == 0 and out['control']['fires'])
    out['all_ok'] = bool(ok); out['secs']['total'] = round(time.time() - t0, 1)
    json.dump(out, open(OUT, 'w'), indent=1)
    print(f"{'ALL OK' if ok else 'SOME CHECK FAILED'}  ({out['secs']['total']:.0f} s) -> {OUT}")
