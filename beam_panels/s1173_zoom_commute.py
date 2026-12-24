"""[Deposit] TGT, Section 1 *What is not proved* (4) (five zooms, about fifteen cell ends, no coarser m' matches). Run by run_tgt.py.
Paper: TGT = "Perpendicular beams in right triangles: above G = 1/4, every staying cell of the limit map has a closed-form region
in each panel, non-empty exactly from a threshold panel on" (in preparation).
Research name: probes/s1173_zoom_commute.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any) and this paragraph.

s1173 keeper (tgt deposit): the panel flow does not commute with the zoom of [CF-SELFSIM] (S), even to leading order.

Supports tgt (tex/tgt/tgt.tex): Section 1, *What is not proved* item (4) ("on five zooms and about fifteen cell ends, no coarser
panel m' matches ... to order o(alpha^2) ... This is a measurement"). Ruling home: rulings.md [NCYL-796].
Research source: data/scratch/s1152/zoomcomm.py (s1152 first look, -> zoomcomm.pkl); same zooms, grids and formulas. New here: the
clean-end selection is made explicit (it was read off the printout by hand in s1152), the verdict is computed, and a record is
written.

PRE-REGISTERED (s1173, promotion of a scratch run). Zoom sigma = [0; c1, c2 + sigma''], G = 1/2 - sigma/4, eps1 = 1 - c1 sigma, for
(c1, c2, G'') = (1, 4, 0.3090), (1, 4, 0.4127), (2, 4, 0.3333 + 1e-4 pi), (1, 8, 0.2763), (3, 4, 0.4472). T_G words read along s''
at G'' and s = eps1 s'' at G (finite_word at a1 = 1e7, 3000 midpoints); matched staying cells (W'', W). Slice ends of R_m(W) at
e = 2G are T_G + A alpha^2 + ...; commuting to leading order <=> rho = A_W / (eps1 A_W'') is ONE constant per zoom.
A cell end is CLEAN when (i) its T_G ends scale by eps1: |T_G(W) end - eps1 T_G(W'') end| <= 2e-13 (a genuine (S) image), (ii)
A'' != 0, and (iii) rho is converged in m: |rho(200)/rho(400) - 1| <= 0.1 % ([NCYL-796]: A stable to ~0.1 %). Ends are
de-duplicated by position (adjacent cells share an end). Claims: (1) five zooms; (2) about fifteen clean ends ([NCYL-796]: "~15
clean boundaries"); (3) in every zoom with >= 2 clean ends, max rho / min rho > 1.1 -- no single m' (= the leading-order commuting
panel) fits. Could come out otherwise: a constant rho per zoom (the instrument resolves 0.1 %).
  DISCLOSED (s1173): the tolerances in (i), (iii) were fixed while writing this file, after the scratch printout had been read;
  the first run used 0.5 % in (iii) and found 19 clean ends (16 at 0.1 %); claim (3) holds at both.
CONTROL (positive): at alpha = 0 the zoom commutes exactly ((S)): the matched ends must include some that scale by eps1 to 2e-13
  (genuine (S) images) AND some that do not (the read-off cell at G is not the image of the cell at G'') -- i.e. filter (i) both
  passes and bites. The panel-level verdict (3) is read only on ends passing it.
PRIOR ART: rulings.py --id NCYL-796 (this measurement, scratch only until now); --grep zoom -> [CF-SELFSIM] (the exact T_G zoom).
DATA: data_index.py --grep zoom -> none; data/scratch/s1152/zoomcomm.pkl (the scratch rows, not needed).
Output: data/s1173_zoom_commute.json.  Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1173_zoom_commute.py  (~5 s)
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import contextlib
import io
import json
import math

import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    from s1125_word_region_census import Word, finite_word
    from s1129_tree_threshold import widths

OUT = 'data/s1173_zoom_commute.json'
BIG = 1e7
MS = (100, 200, 400)
ZOOMS = ((1, 4, 0.3090), (1, 4, 0.4127), (2, 4, 0.3333 + 1e-4 * math.pi), (1, 8, 0.2763), (3, 4, 0.4472))
SCALE_TOL, CONV_TOL, SPREAD = 2e-13, 1e-3, 1.1


def read(G, s, cap=3000):
    sg, dl, L, st = finite_word(s, G, BIG, cap)
    return (sg[:L].astype(np.int8).tobytes(), dl[:L].astype(np.int32).tobytes()) if st == 0 and L >= 2 else None


def runs(keys, ss):
    out = []; i = 0
    while i < len(keys):
        j = i
        while j + 1 < len(keys) and keys[j + 1] == keys[i]:
            j += 1
        if keys[i] is not None and j - i >= 2:
            out.append((keys[i], ss[i], ss[j]))
        i = j + 1
    return out


def ends(Wd, e, m):
    wd, lo, hi = widths(Wd, np.array([e]), m)
    return float(wd[0]), float(lo[0]), float(hi[0])


def W_(k):
    return Word(np.frombuffer(k[0], np.int8).astype(np.int64), np.frombuffer(k[1], np.int32).astype(np.int64))


def zoom(c1, c2, Gpp, N=3000):
    t = 4 * (0.5 - Gpp); sig = 1 / (c1 + 1 / (c2 + t)); G = 0.5 - sig / 4; eps = 1 - c1 * sig
    ss = (np.arange(N) + 0.5) / N
    kpp = [read(Gpp, s) for s in ss]
    Rpp = runs(kpp, ss)
    endrows = []                                        # one per (cell, side)
    for key, a, b in Rpp:
        mid = (a + b) / 2; k2 = read(G, eps * mid)
        if k2 is None:
            continue
        Wpp, Wg = W_(key), W_(k2)
        Tpp = ends(Wpp, 2 * Gpp, None); Tg = ends(Wg, 2 * G, None)
        if Tpp[0] <= 0 or Tg[0] <= 0:
            continue
        Fs = []
        for m in MS:
            app = math.pi / (2 * m + 2 * Gpp); ag = math.pi / (2 * m + 2 * G)
            Fpp = ends(Wpp, 2 * Gpp, m); Fg = ends(Wg, 2 * G, m)
            Fs.append([((Fpp[j] - Tpp[j]) / app ** 2, (Fg[j] - Tg[j]) / ag ** 2) for j in (1, 2)])
        for j, side in ((0, 'lo'), (1, 'hi')):
            App = [F[j][0] for F in Fs]; Ag = [F[j][1] for F in Fs]
            rho = [Ag[i] / (eps * App[i]) if App[i] != 0 else float('nan') for i in range(len(MS))]
            endrows.append(dict(pos=Tpp[1 + j], side=side, Lpp=len(Wpp.sg), L=len(Wg.sg),
                                scale=Tg[1 + j] - eps * Tpp[1 + j], App=App, rho=rho))
    clean = {}
    nscale = 0
    for r in endrows:
        sc_ok = abs(r['scale']) <= SCALE_TOL
        nscale += sc_ok
        rho = r['rho']
        if not (sc_ok and all(a != 0 for a in r['App']) and all(math.isfinite(x) for x in rho)):
            continue
        if abs(rho[1] / rho[2] - 1) > CONV_TOL:
            continue
        clean.setdefault(round(r['pos'], 9), r)          # de-duplicate shared ends
    rh = sorted(r['rho'][2] for r in clean.values())
    return dict(c1=c1, c2=c2, Gpp=Gpp, G=G, eps=eps, nruns=len(Rpp), matched_ends=len(endrows), pass_scale=nscale,
                clean=len(clean), rho_clean=rh, spread=(rh[-1] / rh[0]) if len(rh) >= 2 else None)


if __name__ == '__main__':
    out = []
    for c1, c2, Gpp in ZOOMS:
        z = zoom(c1, c2, Gpp); out.append(z)
        print(f"zoom c1={c1} c2={c2} G''={Gpp:.4f} -> G={z['G']:.6f} eps1={z['eps']:.5f}: {z['matched_ends']} matched ends, "
              f"{z['pass_scale']} scale by eps1 to <= {SCALE_TOL:.0e}, {z['clean']} clean; rho(m=400) at the clean ends: "
              f"{', '.join(f'{x:.1f}' for x in z['rho_clean'])}"
              + (f"; max/min {z['spread']:.2f}" if z['spread'] else ''), flush=True)
    nclean = sum(z['clean'] for z in out)
    multi = [z for z in out if z['clean'] >= 2]
    nomatch = all(z['spread'] > SPREAD for z in multi)
    ctrl = sum(z['pass_scale'] for z in out) >= nclean and sum(z['matched_ends'] - z['pass_scale'] for z in out) > 0
    print(f"SUMMARY: {len(out)} zooms, {nclean} clean cell ends; in each of the {len(multi)} zooms with >= 2 clean ends rho is not "
          f"one constant (max/min > {SPREAD}): {nomatch}")
    print(f"CONTROL: at alpha = 0 the zoom commutes on {sum(z['pass_scale'] for z in out)} matched ends (scale check), and fails on "
          f"{sum(z['matched_ends'] - z['pass_scale'] for z in out)} (not (S) images: the filter bites): {ctrl}")
    ok = len(out) == 5 and nomatch and ctrl
    json.dump(dict(zooms=out, clean_ends=nclean, no_constant_rho=nomatch, control=ctrl, all_ok=ok,
                   tolerances=dict(scale=SCALE_TOL, conv=CONV_TOL, spread=SPREAD)), open(OUT, 'w'), indent=1)
    print(f"{'ALL OK' if ok else 'SOME CHECK FAILED'} -> {OUT}")
