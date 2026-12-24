"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1132_tree_cell.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1132 — queue `s1131-b`: EXACT BOUNDARY FORMULAS of the K = −1 `G > ½` tree cells W(B) at every finite panel.

PRE-REGISTERED (s1132, written before this file's full run; scratch data/scratch/s1132/ found every item: form1–3.py (the core
width, the chain-condition census), edges.py (Möbius vs true e-edges), h2.py (the stage-zone recursion), formal.py /
formal_signed.py (the one-step lemma on random gap vectors), cell.py (symmetry ⊕ the rho_z centre), win.py (edges, clip extent)).
  Objects (general_triangles.md §s1131, §s1132). Panel m, e in (1, 2), al = pi/(2m + e); gaps g_h, f_h and the staircase IET
  ([STAIR-IET]); stage profiles P_0 = panel, P_i = Phi_{L_i}^{-1} P_{i-1} (inverse Hecke maps on (kg, kf), ph + al at R, T);
  at a stage write g0, g1, f0, L0 = g0 + f0 for its level-0 gaps. FORMAL interval I(t, gamma) = the IET constraint set of the
  token word t (launch zone (f0, L0), each letter's piece, the close D at level 0), computed for ANY real gamma.
  RECURSION ([TREE-CELL]): start at P_n with B = ZF: (lo, hi) = (max(f0, g0 + g1), min(L0, 2g0 + g1)), close shift c = −(g0 + g1);
  for i = n..1 (letter L_i, source P_i -> image P_{i−1}, G := g0(P_{i−1})): S: shift by +(g0 + g1), c −= g0 + g1; R: shift by
  G − g0, c kept; T: x -> K − x, K = 2G + L0 + f0, c -> g0 − c − 2G − L0 − f0 (source gaps); THEN intersect with the image's own
  zones: lo = max(lo, f0', −c), hi = min(hi, L0', g0' − c) (image gaps, image c).
  Claims. (K1) the recursion's width hi − lo equals the IET word width at the panel (both <= 0 or |diff| < 1e−9) for ALL |W| <= 6
  (1093) × m in {2H + 2, 2H + 3, 2H + 6, 40} × 150 e: 100 %; and equals the s1129 instrument (`widths`) on 400 random
  (W <= 5, m, e): 100 %.
  (K2) symmetry: the alive interval's midpoint is (L0 − c)/2 at the panel (to 1e−10) and s-centre B_0 − (L0 − c)/2 equals
  [TREE-RHO]'s period centre −cot al · Im[(1, w) rho_z(W) P(B)] (to 1e−9) on >= 1000 alive points: 100 %. Hence width =
  min(core, overlaps) with core = min(f0 − g1, 2g0 + g1 − f0)(P_n) and overlap_j = min(L0 + c, g0 − f0 − c)(P_j), j < n:
  the same 100 % as (K1).
  (K3) ONE-STEP FORMAL LEMMA: I(sigma_L t, Phi_L gamma) = (transport of I(t, gamma)) ∩ image zones, for random gamma with g >= 0,
  f SIGNED, G = g~_0 SIGNED (no validity, no g~_0 >= g_0), every |W| <= 4 and L in {S, R, T}: 100 %.
  (K4) DOMAIN: at panel points where some stage has kg^(i) < 0 (an R pulled back at kappa > lam, or a T at kappa < lam), the IET
  width is <= 0: 100 % (the first-letter argument).
  (K5) END TO END across a CLIP edge: for 24 (W, m) whose e-window has a clip-bound edge, at an e inside the clip zone the finite
  ORBIT (s1125 finite_word) launched at the true interval's midpoint reproduces W letter for letter, and launched just outside the
  true interval but inside the core interval (where the Möbius formula alone would put the cell) does NOT: 100 % both.
  Controls (MUST FIRE). (C1) drop the zones from the recursion: (K1) fails on >= 1 point. Could it come out otherwise? Yes — if
  g~_0 >= g_0 held at every R, T on the panel (as in T_G) the zones would never bind. (C2) (K3) with g allowed NEGATIVE: fails on
  >= 1 sample. (C3) core alone (min(f0 − g1, 2g0 + g1 − f0) at P_n, no overlaps): mismatches the IET on >= 1 alive point.
  ⚠ AMENDED after run 1 (K5 FAIL 17/24, below): (K5)'s outside points are restricted to the LAUNCH DOMAIN s in (B_{−1}, 1); a row
  with no in-domain outside point is skipped. Edge census split by whether the PANEL stage's own zone binds (s = 1 or the panel
  close zone) or only an inner stage's.
  Descriptive (not pass/fail): fraction of e-window edges that are clip edges (|W| <= 5); clip e-extent × m² for a few words.
PRIOR ART: rulings.py --grep half-width / "close shift" / "launch zone" / "width formula" -> other objects (WFLOOR-*, NCYL-122,
  OPS-289); boundary formula -> [CPRIME-063] (centres, s1125); ledger grep "half-width", "R_W": §s1126 (3) defines R_W = the REAL
  part of the period (a companion, not a radius); centres are [TREE-RHO] (R4) (§s1127–§s1128, MEASURED, centres only). NEW here:
  the width (core = Möbius image of J_B, clips = launch-zone overlaps at R/T stages), the formal lemma, the symmetry.
OUTCOME run 1 (s1132, 45.9 s): FAIL on (K5) only — outside-rejected 17/24. All 7 failures put the outside point at s > 1, beyond
  the launch domain (B_{−1}, 1): those cells' upper edge IS s = 1 (the panel's own launch zone, [STAIR-IET]'s (f0, L0)), and the
  finite-orbit instrument does not enforce the domain (diagnosed data/scratch/s1132/k5diag.py; the in-domain side was rejected
  24/24). Every other item met: (K1) 655 800/655 800 (alive 2 619), widths 692/692 · (K2) overlap form 0 bad; midpoint 6.7e−16,
  rho_z centre 7.4e−15 on 1 000 · (K3) S/R/T 0 bad of 9 680 each · (K4) 579 600 negative-stage points, 0 alive · (C1) 591 ·
  (C2) 13 · (C3) 62 — all fire. Descriptive: edges core 1 329, clip 659 (runs != 1 on the grid: 89, sub-grid cells); clip
  e-extent × m² ≈ 0.04–0.3, flat in m (T 0.23/0.20/0.20/0.24 at m = 4/8/20/40).
OUTCOME run 2 (s1132, after the (K5) amendment, 45.4 s; data/s1132_tree_cell.json): ALL PRE-REGISTERED ITEMS MET — (K1) to (K4)
  and the controls as run 1; (K5) 24/24 inside, 24/24 outside rejected. Edges: core 1 329, clip 659 = panel stage 326 ⊕ inner
  only 333.
DATA: data_index.py --grep width -> cell_store `width` (billiard cells (P, Q), other object); window, tree -> none.
Usage: probes/s1132_tree_cell.py -> data/s1132_tree_cell.json
"""
import io, contextlib, itertools, json, math, random, time
import numpy as np
import mpmath as mp

with contextlib.redirect_stdout(io.StringIO()):
    from s1129_tree_threshold import tokword, letters, h_top, widths
    from s1125_rung_levels import to_word
    from s1125_word_region_census import finite_word
    from s1131_tree_thresh_proof import panel_gaps, word_interval, panel_params, phi, apply_sub
    from s1127_tree_rho import rho as rhoz

OUT = 'data/s1132_tree_cell.json'
HT = {'U': 1, 'Z': 0, 'D': -1}


def stages(W, e, m):
    al, ph, kg, kf = panel_params(e, m); lam = 2 * math.cos(al); st = [(kg, kf, ph)]
    for L in W:
        if L == 'S': kf = kf - lam * kg
        elif L == 'R': kg, kf = lam * kg - kf, kg; ph += al
        else: kg, kf = kf - lam * kg, kg; ph += al
        st.append((kg, kf, ph))
    return al, st


def lev0(s, al):
    kg, kf, ph = s
    return kg * math.cos(ph), kg * math.cos(ph + 2 * al), kf * math.cos(ph + al)


def cell(W, e, m, zones=True):
    """-> (lo, hi, c, core, overlaps) in panel IET coordinates."""
    al, st = stages(W, e, m)
    g0, g1, f0 = lev0(st[-1], al); L0 = g0 + f0
    lo, hi = max(f0, g0 + g1), min(L0, 2 * g0 + g1); c = -(g0 + g1); core = min(f0 - g1, 2 * g0 + g1 - f0); ov = []
    for i in range(len(W) - 1, -1, -1):
        L = W[i]; G0, G1, F0 = lev0(st[i], al)
        if L == 'S': lo, hi, c = lo + g0 + g1, hi + g0 + g1, c - g0 - g1
        elif L == 'R': lo, hi = lo + G0 - g0, hi + G0 - g0
        else:
            K = 2 * G0 + L0 + f0; lo, hi = K - hi, K - lo; c = g0 - c - 2 * G0 - L0 - f0
        g0, g1, f0 = G0, G1, F0; L0 = g0 + f0
        if zones: lo = max(lo, f0, -c); hi = min(hi, L0, g0 - c)
        ov.append(min(L0 + c, g0 - f0 - c))
    return lo, hi, c, core, ov


def close_shift(t, g, f):
    S = 0.0; h = 0
    for tk in t:
        S += (f[h - 1] - g[h]) if tk == 'D' else ((-g[h] + f[h + 1]) if tk == 'U' else (-g[h] - g[h + 1])); h += HT[tk]
    return S


def step_transport(L, t, g, f, gt, ft):
    lo, hi = word_interval(t, g, f)
    if hi - lo <= 0: return -1.0
    c = close_shift(t, g, f); g0, g1, f0 = g[0], g[1], f[0]; L0 = g0 + f0; G0, F0 = gt[0], ft[0]
    if L == 'S': lo, hi, c = lo + g0 + g1, hi + g0 + g1, c - g0 - g1
    elif L == 'R': lo, hi = lo + G0 - g0, hi + G0 - g0
    else:
        K = 2 * G0 + L0 + f0; lo, hi = K - hi, K - lo; c = g0 - c - 2 * G0 - L0 - f0
    return min(hi, G0 + F0, G0 - c) - max(lo, F0, -c)


def same(a, b): return (a <= 1e-12 and b <= 1e-12) or abs(a - b) < 1e-9


def bis(F, a, b, n=60):
    fa = F(a) > 0
    for _ in range(n):
        c = (a + b) / 2
        if (F(c) > 0) == fa: a = c
        else: b = c
    return (a + b) / 2


def main():
    t0 = time.time(); rng = random.Random(11321); out = {}
    words6 = [''.join(W) for n in range(7) for W in itertools.product('SRT', repeat=n)]
    words5 = [w for w in words6 if len(w) <= 5]; words4 = [w for w in words6 if len(w) <= 4]
    # (K1), (K2) width/overlap form, (C1), (C3), (K4)
    n = bad = alive = c1 = c3 = badov = 0; k4n = k4bad = 0; wc = 0.0
    for W in words6:
        t = tokword(W); H = h_top(t)
        for m in (2 * H + 2, 2 * H + 3, 2 * H + 6, 40):
            for e in np.linspace(1.0003, 1.9997, 150):
                g, f = panel_gaps(e, m, H + 1); a, b = word_interval(t, g, f); wi = b - a
                lo, hi, c, core, ov = cell(W, e, m); w = hi - lo; n += 1; alive += wi > 1e-12
                bad += not same(wi, w); badov += not same(wi, min([core] + ov))
                lz, hz = cell(W, e, m, zones=False)[:2]; c1 += not same(wi, hz - lz)
                if wi > 1e-12: c3 += not same(wi, core)
                al, st = stages(W, e, m)
                if min(s[0] for s in st) < 0: k4n += 1; k4bad += wi > 1e-12
    out['K1_iet'] = dict(n=n, alive=alive, bad=bad, met=bad == 0)
    out['K2_overlap_form'] = dict(bad=badov, met=badov == 0)
    out['C1'] = dict(fails_without_zones=c1, fires=c1 > 0); out['C3'] = dict(core_alone_mismatch_alive=c3, fires=c3 > 0)
    out['K4'] = dict(n_neg_stage=k4n, alive_there=k4bad, met=k4n > 0 and k4bad == 0)
    # (K1) vs s1129 widths
    n = bad = alv = 0
    for _ in range(400):
        W = rng.choice(words5); t = tokword(W); H = h_top(t); m = 2 * H + 2 + rng.choice([0, 0, 1, 3, 10])
        e = rng.uniform(1.0003, 1.9997); Wd = to_word(letters(t)); w1 = widths(Wd, np.array([e]), m)[0][0]
        lo, hi = cell(W, e, m)[:2]; n += 1; bad += not same(w1, hi - lo); alv += w1 > 1e-12
    # widths at random e is mostly empty: add points sampled INSIDE each cell's window
    for W in rng.sample(words5, 120):
        t = tokword(W); H = h_top(t); m = 2 * H + 2 + rng.choice([0, 1, 4]); Wd = to_word(letters(t))
        es = np.linspace(1.0003, 1.9997, 2000); ws = [cell(W, e, m) for e in es]; ins = [e for e, r in zip(es, ws) if r[1] - r[0] > 0]
        for e in rng.sample(ins, min(3, len(ins))):
            w1 = widths(Wd, np.array([e]), m)[0][0]; lo, hi = cell(W, e, m)[:2]; n += 1; bad += not same(w1, hi - lo); alv += w1 > 1e-12
    out['K1_widths'] = dict(n=n, alive=alv, bad=bad, met=bad == 0)
    # (K2) symmetry and rho_z centre
    n = badm = badr = 0; wm = wr = 0.0
    while n < 1000:
        W = rng.choice(words5); t = tokword(W); H = h_top(t); m = 2 * H + 2 + rng.choice([0, 1, 4, 20]); e = rng.uniform(1.0003, 1.9997)
        lo, hi, c, core, ov = cell(W, e, m)
        if hi - lo <= 1e-9: continue
        g, f = panel_gaps(e, m, H + 1); L0 = g[0] + f[0]; n += 1
        wm = max(wm, abs((lo + hi) / 2 - (L0 - c) / 2)); badm += abs((lo + hi) / 2 - (L0 - c) / 2) > 1e-10
        al = math.pi / (2 * m + e); B0 = math.sin((e + 1) * al) / math.sin(al)
        A = mp.pi / (2 * m + mp.mpf(e)); z = mp.e ** (2j * A); ww = mp.e ** (1j * mp.mpf(e) * A); P = rhoz(W, z, lib=mp)
        Cs = float(-mp.cot(A) * mp.im(P[0] + ww * P[1])); wr = max(wr, abs(Cs - (B0 - (L0 - c) / 2))); badr += abs(Cs - (B0 - (L0 - c) / 2)) > 1e-9
    out['K2_symmetry'] = dict(n=n, mid_bad=badm, worst_mid=wm, rhoz_bad=badr, worst_rhoz=wr, met=badm == 0 and badr == 0)
    # (K3), (C2)
    k3 = {}; c2 = 0
    for neg_g in (False, True):
        for L in 'SRT':
            n = bad = alv = 0
            for W in words4:
                t = tokword(W); H = h_top(t); t2 = apply_sub(L, t)
                for _ in range(80):
                    N = H + 3
                    g = [rng.uniform(-0.4 if neg_g else 0.0, 1) for _ in range(N + 2)]
                    f = [rng.uniform(-0.6, 2) for _ in range(N + 1)]; G0 = rng.uniform(-0.3, 1.3)
                    gt, ft = phi(L, g, f, G0); a, b = word_interval(t2, gt, ft); w1 = b - a; w2 = step_transport(L, t, g, f, gt, ft)
                    n += 1; alv += w1 > 1e-12; bad += not same(w1, w2)
            if neg_g: c2 += bad
            else: k3[L] = dict(n=n, alive=alv, bad=bad)
    out['K3'] = dict(k3, met=all(v['bad'] == 0 for v in k3.values())); out['C2'] = dict(fails_with_negative_g=c2, fires=c2 > 0)
    # (K5) end to end across clip edges; descriptive edge census
    es = np.linspace(1 + 1e-7, 2 - 1e-7, 1501); edges = dict(core=0, clip=0, clip_panel_stage=0, clip_inner_only=0, runs_not_1=0); cand = []
    for W in words5:
        H = sum(c in 'RT' for c in W)
        for m in (2 * H + 2, 2 * H + 3, 2 * H + 6):
            F = lambda e: (lambda r: r[1] - r[0])(cell(W, e, m))
            v = np.array([F(e) for e in es]) > 0; runs = int(np.sum(v[1:] & ~v[:-1]) + v[0])
            if runs != 1: edges['runs_not_1'] += 1; continue
            idx = np.where(v)[0]
            for j, side in ((idx[0], -1), (idx[-1], 1)):
                if not (0 < j < len(es) - 1): continue
                eb = bis(F, es[j], es[j + side]); r = cell(W, eb - side * 1e-10, m)
                kind = 'core' if r[3] <= (r[1] - r[0]) + 1e-12 else 'clip'; edges[kind] += 1
                if kind == 'clip': edges['clip_panel_stage' if r[4][-1] <= (r[1] - r[0]) + 1e-12 else 'clip_inner_only'] += 1
                if kind == 'clip': cand.append((W, m, eb, side))
    out['edges_descriptive'] = edges
    e2e = []; rng.shuffle(cand)
    for W, m, eb, side in cand:
        if len(e2e) >= 24: break
        # step inward until the core exceeds the true width by a visible margin
        for d in (1e-6, 1e-5, 1e-4, 1e-3):
            e = eb - side * d; lo, hi, c, core, ov = cell(W, e, m)
            if hi - lo > 1e-9 and core > (hi - lo) + 1e-7: break
        else: continue
        t = tokword(W); Wd = to_word(letters(t)); al = math.pi / (2 * m + e); B0 = math.sin((e + 1) * al) / math.sin(al)
        g, f = panel_gaps(e, m, h_top(t) + 1); L0 = g[0] + f[0]; C = (L0 - c) / 2; hw_core = core / 2; hw = (hi - lo) / 2
        def follows(x):
            sg, dl, Lr, st = finite_word(B0 - x, e / 2, m, 400000)
            return bool(st == 0 and Lr == len(Wd.sg) and (sg[:Lr] == Wd.sg).all() and (dl[:Lr] == Wd.dl).all())
        xin = C; xout = C + (hw + min(hw_core, 2 * hw + 1e-6)) / 2 if hw_core > hw else None
        Bm1 = math.sin((e - 1) * al) / math.sin(al)
        side_out = [x for x in (C + (hw + hw_core) / 2, C - (hw + hw_core) / 2) if Bm1 < B0 - x < 1]   # run 2: launch domain only
        if not side_out: continue
        ok_in = follows(xin); ok_out = not any(follows(x) for x in side_out)
        e2e.append(dict(W=W, m=m, e=e, inside=ok_in, outside_rejected=ok_out, n_out=len(side_out), hw=hw, hw_core=hw_core))
    out['K5'] = dict(n=len(e2e), inside_ok=sum(r['inside'] for r in e2e), outside_ok=sum(r['outside_rejected'] for r in e2e),
                     rows=e2e, met=len(e2e) == 24 and all(r['inside'] and r['outside_rejected'] for r in e2e))
    # descriptive: clip extent × m²
    ext = {}
    for W in ('T', 'SR', 'TR', 'TT', 'ST', 'RT', 'SSR'):
        H = sum(c in 'RT' for c in W); ext[W] = []
        for m in (2 * H + 2, 8, 20, 40):
            if m < 2 * H + 2: continue
            eg = np.linspace(1 + 1e-7, 2 - 1e-7, 20001); h = eg[1] - eg[0]; k = 0
            for e in eg:
                r = cell(W, e, m)
                if r[1] - r[0] > 0 and r[3] > (r[1] - r[0]) + 1e-13: k += 1
            ext[W].append((m, k * h, k * h * m * m))
    out['clip_extent_descriptive'] = ext
    out['ALL_MET'] = all(out[k]['met'] for k in ('K1_iet', 'K1_widths', 'K2_overlap_form', 'K2_symmetry', 'K3', 'K4', 'K5')) \
        and out['C1']['fires'] and out['C2']['fires'] and out['C3']['fires']
    out['seconds'] = round(time.time() - t0, 1)
    json.dump(out, open(OUT, 'w'), indent=1, default=float)
    for k in ('K1_iet', 'K1_widths', 'K2_overlap_form', 'K2_symmetry', 'K3', 'K4', 'C1', 'C2', 'C3', 'edges_descriptive'): print(k, out[k])
    print('K5', {k: v for k, v in out['K5'].items() if k != 'rows'})
    for W, v in ext.items(): print('clip', W, [(m, f'{a:.2e}', f'{b:.3f}') for m, a, b in v])
    print('ALL_MET', out['ALL_MET'], out['seconds'], 's')


if __name__ == '__main__':
    main()
