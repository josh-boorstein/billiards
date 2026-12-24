"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1131_tree_thresh_proof.py, copied verbatim except this paragraph and, if it had one, its research sys.path
line (replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1131 — queue `s1129-a`: the PROOF of [TREE-THRESH]'s sufficiency, by the STAIRCASE IET and the tree maps as LINEAR GAP MAPS.

PRE-REGISTERED (s1131, written before this file's full run; scratch data/scratch/s1131/ found every item: zz.py, stair.py,
phicheck.py, tfit.py, tcheck.py, chain.py, jw.py, scan2.py).
  Objects (general_triangles.md §s1131). Panel m, e in (1, 2), al = pi/(2m + e), U_y = sin(y al)/sin al. GAPS g_h = U_{2h+1} −
  U_{e+2h−1}, f_h = U_{e+2h+1} − U_{2h+1}. STAIRCASE IET: level h = (0, g_h + f_h); D = (0, g_h) -> level h−1 at x + f_{h−1} − g_h;
  U = (g_h, g_h + g_{h+1}) -> level h+1 at x − g_h + f_{h+1}; Z = (g_h + g_{h+1}, g_h + f_h) -> level h at x − g_h − g_{h+1};
  LAUNCH ZONE = the top g_0 of level 0; the word closes at the first D from level 0. GAP MAPS (source -> image):
  S: g' = g, f'_h = f_h + g_h + g_{h+1};  R: g~_{h+1} = f_h, f~_h = f_{h−1} + f_h − g_h (h >= 1), f~_0 = g~_0 − g_0 + f_0;
  T: g~_{h+1} = f_h, f~_h = f_{h−1} + f_h + g_h (h >= 1), f~_0 = g~_0 + g_0 + f_0; g~_0 free with g~_0 >= g_0 (R, T).
  PROFILE: g_h = kg cos(ph + 2h al), f_h = kf cos(ph + (2h+1) al); panel: ph = e al/2, kg = 2 sin((1 − e/2)al)/sin al,
  kf = 2 sin(e al/2)/sin al; lam = 2 cos al; S: (kg, kf + lam kg); R: (kf, lam kf − kg), ph − al; T: (kf, lam kf + kg), ph − al.
  Claims. (K1) the staircase launch interval of tok(W) equals the keeper word region R_m(W) (s1129 `widths`) — signed width to
  1e−9, or both <= 0 — on random (W, e, m), m >= 2h_top + 2: 100 %.
  (K2) for VALID gaps (g >= 0, f_h >= g_{h+1}) and g~_0 >= g_0: width(L(W), Phi_L gamma) = width(W, gamma) (or both <= 0) for
  L in {S, R, T}, random near-profile gaps, all |W| <= 3: 100 %.
  (K3) Phi_L maps the profile (al, ph, kg, kf) to the profile with the stated (ph', kg', kf'), levels 1..N (and level 0 with
  g~_0 := kf cos(ph − al)), to 1e−12: 100 %.
  (K4) CHAIN => REALIZED: at every (W, m, e) of a 1200-point e-scan, m in {2H + 2, 2H + 3}, all |W| <= 5, where the pulled-back
  chain holds (valid at every stage; at each R, T pulled back the source has kf cos(ph − al) >= kg cos ph; base 2g_0 + g_1 > f_0),
  the panel realizes W: 0 failures.
  (K5) H(W) = #R + #T = h_top(tok(W)) on all |W| <= 6 (1093); the kappa-interval J_W (index form) is non-empty at m = 2H + 2 for
  all 1093, its x-coordinate before each R/T push is < 1 + (inner R-run) <= H + 1; and the window-midpoint e (bisection) realizes
  W by the s1125 finite ORBIT, letter for letter, for 24 words incl. (RS)^7 (18 816 tokens): 100 %.
  Controls (MUST FIRE). (C1) drop the T-source condition from the chain: (K4) fails on >= 1 point. Could it come out otherwise? Yes:
  if the level-0 condition were automatic (as in T_G) the control would pass with 0 failures. (C2) one panel below the cap
  (m = 2H + 1) the profile's top gap g_{H+1} < 0 for EVERY e in (1, 2) (necessity = admissibility), on all 1093.
OUTCOME (s1131): run 1 FAIL on (K2) only — S 1, R 9, T 3 mismatches, all on INVALID sources: the near-profile generator let
  cos(ph + 2h al) go negative at high levels (a generator bug, not a counterexample; diagnosed data/scratch/s1131/k2diag.py). Fixed
  (al scaled so every gap is positive; asserted). Run 2: ALL PRE-REGISTERED ITEMS MET (6.8 s; data/s1131_tree_thresh_proof.json):
  (K1) 720/720 · (K2) S/R/T 0 bad of 4 800 each (alive 287/295/289) · (K3) worst 3.1e−15 · (K4) 9 311/9 311 · (K5) H = #R + #T
  1093/1093, J_W empty 0, x-bound violations 0, end-to-end orbit 24/24 incl. (RS)^7 · (C1) FIRES 313 failures without the T-source
  condition · (C2) FIRES 1093/1093 (top gap < 0 at every e one panel below the cap).
PRIOR ART: rulings.py --grep "gap vector" -> none; hecke -> other objects (SEAM-001, NB-*); "interval exchange" -> LIT-018,
  NCYL-589 (other objects). Ledger grep "staircase", "weighted": cf_width_laws.md §s671 [TG-MALAGA] (finite first-pair walk =
  weighted Malaga map, cylinder chain E_n = 2 sin(pi x beta/2) cos(pi x(n + G/2)) — our g_h·sin al), §s672 [TG-R2W] (closed under
  Ralston's (R2) on a window — our R step, different coordinates), §s672b [TG-LADDER] (the ladder stops at the cusp band). NEW
  here: S, T as linear gap maps; tree closure of the cos-profile with Hecke matrices; the index coordinate; the application.
  [NCYL-788] (panels do not map to panels — consistent: the image is a GENERALIZED panel, kappa free).
DATA: data_index.py --grep gap -> s439 cell gaps (other object); threshold, tree -> none on this object.
Usage: probes/s1131_tree_thresh_proof.py  -> data/s1131_tree_thresh_proof.json
"""
import io, contextlib, itertools, json, math, random, sys, time
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    from s1129_tree_threshold import tokword, letters, h_top, widths
    from s1125_rung_levels import to_word
    from s1125_word_region_census import finite_word
    from s1128_tree_subst import SUB

OUT = 'data/s1131_tree_thresh_proof.json'
HT = {'U': 1, 'Z': 0, 'D': -1}


def apply_sub(L, t):
    d, pre, suf = SUB[L]; return pre + ''.join(d[c] for c in t) + suf


def panel_gaps(e, m, N):
    al = math.pi / (2 * m + e); sa = math.sin(al); U = lambda y: math.sin(y * al) / sa
    return ([U(2 * h + 1) - U(e + 2 * h - 1) for h in range(N + 2)], [U(e + 2 * h + 1) - U(2 * h + 1) for h in range(N + 1)])


def gen_panel(al, ph, kg, kf, N):
    return ([kg * math.cos(ph + 2 * h * al) for h in range(N + 2)], [kf * math.cos(ph + (2 * h + 1) * al) for h in range(N + 1)])


def word_interval(t, g, f):
    lo, hi = f[0], g[0] + f[0]; S = 0.0; h = 0
    for tk in t + 'D':
        if h < 0 or h >= len(f): return -1.0, -2.0
        if tk == 'D': a, b, sh = 0.0, g[h], (f[h - 1] - g[h]) if h > 0 else 0.0
        elif tk == 'U':
            if h + 1 >= len(f): return -1.0, -2.0
            a, b, sh = g[h], g[h] + g[h + 1], -g[h] + f[h + 1]
        else: a, b, sh = g[h] + g[h + 1], g[h] + f[h], -g[h] - g[h + 1]
        lo = max(lo, a - S); hi = min(hi, b - S); S += sh; h += HT[tk]
    return (lo, hi) if h == -1 else (-1.0, -2.0)


def phi(L, g, f, g0t=None):
    if L == 'S': return g[:], [f[h] + g[h] + g[h + 1] for h in range(len(f))]
    gt = [g0t] + list(f) + [0.0]
    if L == 'R': ft = [g0t - g[0] + f[0]] + [f[h - 1] + f[h] - g[h] for h in range(1, len(f))] + [f[-1] - g[-1]]
    else: ft = [g0t + g[0] + f[0]] + [f[h - 1] + f[h] + g[h] for h in range(1, len(f))] + [f[-1] + g[-1]]
    return gt, ft


def panel_params(e, m):
    al = math.pi / (2 * m + e); sa = math.sin(al)
    return al, e * al / 2, 2 * math.sin((1 - e / 2) * al) / sa, 2 * math.sin(e * al / 2) / sa


def chain(W, al, ph, kg, kf, tcond=True):
    lam = 2 * math.cos(al); sl = []
    valid = lambda kg, kf, ph: min(kg, kf, kf * math.cos(ph + al) - kg * math.cos(ph + 2 * al))
    sl.append(valid(kg, kf, ph))
    for L in W:
        if L == 'S': kf = kf - lam * kg
        elif L == 'R':
            kg, kf = lam * kg - kf, kg; ph += al
            sl.append(kf * math.cos(ph - al) - kg * math.cos(ph))      # g~_0 >= g_0 (equivalently: image valid at level 0)
        else:
            kg, kf = kf - lam * kg, kg; ph += al
            if tcond: sl.append(kf * math.cos(ph - al) - kg * math.cos(ph))
        sl.append(valid(kg, kf, ph))
    sl.append(lam * kg * math.cos(ph + al) + kg * math.cos(ph) - kf * math.cos(ph + al))
    return min(sl) > 0


def irho(x, al): return math.sin(x * al) / math.sin((x + 1) * al)
def rho(x, al): return math.sin((x + 1) * al) / math.sin(x * al)
def xof(kap, al):        # kappa = rho_x  <=>  cot(x al) = (kappa − cos al)/sin al
    return math.atan2(math.sin(al), kap - math.cos(al)) / al


def J_W(W, al, m, track=None):
    H = sum(c in 'RT' for c in W); lam = 2 * math.cos(al); k = m - 2 - H; run = 0
    lo, hi = irho(k, al), lam + rho(m - H - 1, al)
    for L in reversed(W):
        if L == 'S': lo, hi = lo + lam, hi + lam; run = 0
        else:
            if track is not None: track.append((xof(hi, al), 1 + run))
            lo = max(lo, irho(k + 2, al))
            if lo >= hi: return None
            if L == 'T': lo, hi = lam + 1 / hi, lam + 1 / lo; run = 0
            else: lo, hi = lam - 1 / lo, lam - 1 / hi; run += 1
            k += 1
    return lo, hi


def kappa0(e, m):
    al = math.pi / (2 * m + e); return math.sin(e * al / 2) / math.sin((1 - e / 2) * al)


def window(W, m):
    def F(e, j):
        J = J_W(W, math.pi / (2 * m + e), m)
        return None if J is None else kappa0(e, m) - J[j]
    def root(j):
        a, b = 1 + 1e-13, 2 - 1e-13
        for _ in range(200):
            c = (a + b) / 2; v = F(c, j)
            if v is None: return None
            a, b = (c, b) if v < 0 else (a, c)
        return (a + b) / 2
    r1, r0 = root(1), root(0)
    return (min(r1, r0), max(r1, r0)) if r1 and r0 else None


def main():
    t0 = time.time(); rng = random.Random(11310); out = {}
    words6 = [''.join(W) for n in range(7) for W in itertools.product('SRT', repeat=n)]
    words5 = [w for w in words6 if len(w) <= 5]; words3 = [w for w in words6 if len(w) <= 3]
    # (K1)
    n = bad = 0
    for W in words5[:120]:
        t = tokword(W); H = h_top(t); Wd = to_word(letters(t))
        for _ in range(6):
            m = 2 * H + 2 + rng.choice([0, 0, 1, 4]); e = rng.uniform(1.0001, 1.9999)
            g, f = panel_gaps(e, m, H + 1); lo, hi = word_interval(t, g, f)
            w1 = widths(Wd, np.array([e]), m)[0][0]; w2 = hi - lo; n += 1
            bad += not ((w1 <= 1e-12 and w2 <= 1e-12) or abs(w1 - w2) < 1e-9)
    out['K1'] = dict(n=n, bad=bad, met=bad == 0)
    # (K2)
    def near_profile(N):
        ph = rng.uniform(0.0, 0.5); al = rng.uniform(0.03, 1.0) * (math.pi / 2 - 0.05 - ph) / (2 * N + 4); kf = rng.uniform(1.0, 4.0)   # all gaps > 0 (run 1 bug: invalid)
        g = [math.cos(ph + 2 * h * al) * rng.uniform(0.9, 1.1) for h in range(N + 2)]
        assert min(g) > 0
        f = [max(g[h + 1] * 1.01, kf * math.cos(ph + (2 * h + 1) * al) * rng.uniform(0.9, 1.1)) for h in range(N + 1)]
        return g, f
    k2 = {}
    for L in 'SRT':
        n = bad = alive = 0
        for W in words3:
            t = tokword(W); H = h_top(t); t2 = apply_sub(L, t)
            for _ in range(120):
                g, f = near_profile(H + 2); g0t = g[0] * rng.uniform(1.0, 1.6)
                gt, ft = phi(L, g, f, g0t); a = word_interval(t, g, f); b = word_interval(t2, gt, ft)
                w1, w2 = a[1] - a[0], b[1] - b[0]; n += 1; alive += w1 > 1e-12
                bad += not ((w1 <= 1e-12 and w2 <= 1e-12) or abs(w1 - w2) < 1e-9)
        k2[L] = dict(n=n, alive=alive, bad=bad)
    out['K2'] = dict(k2, met=all(v['bad'] == 0 for v in k2.values()))
    # (K3)
    worst = 0.0
    for _ in range(300):
        al = rng.uniform(0.02, 0.3); ph = rng.uniform(0, 0.6); kg = rng.uniform(0.5, 2); kf = rng.uniform(0.5, 4); lam = 2 * math.cos(al)
        g, f = gen_panel(al, ph, kg, kf, 6)
        for L, (p2, kg2, kf2) in (('S', (ph, kg, kf + lam * kg)), ('R', (ph - al, kf, lam * kf - kg)), ('T', (ph - al, kf, lam * kf + kg))):
            gt, ft = phi(L, g, f, kf * math.cos(ph - al))
            g2, f2 = gen_panel(al, p2, kg2, kf2, 7)
            nn = len(f) - 1
            worst = max(worst, max(abs(gt[h] - g2[h]) for h in range(nn + 1)), max(abs(ft[h] - f2[h]) for h in range(nn)))
    out['K3'] = dict(worst=worst, met=worst < 1e-12)
    # (K4) and (C1)
    n = bad = 0; c1 = 0
    for W in words5:
        t = tokword(W); H = sum(c in 'RT' for c in W)
        for m in (2 * H + 2, 2 * H + 3):
            for e in np.linspace(1.0005, 1.9995, 1200):
                P = panel_params(e, m); ok = chain(W, *P); ok0 = chain(W, *P, tcond=False)
                if not (ok or ok0): continue
                g, f = panel_gaps(e, m, H + 1); lo, hi = word_interval(t, g, f); real = hi - lo > 0
                if ok: n += 1; bad += not real
                if ok0 and not real: c1 += 1
    out['K4'] = dict(n_chain_true=n, bad=bad, met=bad == 0); out['C1'] = dict(fails_without_tcond=c1, fires=c1 > 0)
    # (K5) and (C2)
    hmis = sum(h_top(tokword(W)) != sum(c in 'RT' for c in W) for W in words6)
    empt = 0; xbad = 0; c2 = 0
    for W in words6:
        H = sum(c in 'RT' for c in W); m = 2 * H + 2
        for e in (1.05, 1.5, 1.95):
            tr = []; J = J_W(W, math.pi / (2 * m + e), m, tr); empt += J is None
            xbad += sum(not (x < r and r <= H + 1) for x, r in tr)
        al = lambda e: math.pi / (2 * (2 * H + 1) + e)
        c2 += all(math.cos(e * al(e) / 2 + (2 * H + 2) * al(e)) < 0 for e in np.linspace(1.0001, 1.9999, 200))
    e2e = []
    deep = ['RS' * k for k in range(1, 8)] + ['RSS' * k for k in (2, 3, 4)] + ['TTTTT', 'TTTTTT', 'TRTRTRT', 'STRSTRST', 'RRRRRR',
            'SSSSR', 'STRRR', 'RTSTRS', 'TSRTSR', 'SRTSRT', 'RRTTSS', 'TTRRSS', 'SSTTRR', 'RSTRST']
    for W in deep:
        t = tokword(W); H = sum(c in 'RT' for c in W); m = 2 * H + 2; w = window(W, m)
        if not w: e2e.append((W, False, None)); continue
        e = (w[0] + w[1]) / 2; g, f = panel_gaps(e, m, H + 1); lo, hi = word_interval(t, g, f)
        al = math.pi / (2 * m + e); s = math.sin((e + 1) * al) / math.sin(al) - (lo + hi) / 2   # launch s = B_0 − x (x from B_{−1})
        Wd = to_word(letters(t)); sg, dl, Lr, st = finite_word(s, e / 2, m, 400000)
        okw = bool(st == 0 and Lr == len(Wd.sg) and (sg[:Lr] == Wd.sg).all() and (dl[:Lr] == Wd.dl).all())
        e2e.append((W, okw, len(t)))
    out['K5'] = dict(h_mismatch=hmis, J_empty=empt, x_bound_viol=xbad, e2e=e2e,
                     met=hmis == 0 and empt == 0 and xbad == 0 and all(r[1] for r in e2e))
    out['C2'] = dict(top_gap_negative_all_e=c2, of=len(words6), fires=c2 == len(words6))
    out['ALL_MET'] = all(out[k]['met'] for k in ('K1', 'K2', 'K3', 'K4', 'K5')) and out['C1']['fires'] and out['C2']['fires']
    out['seconds'] = round(time.time() - t0, 1)
    json.dump(out, open(OUT, 'w'), indent=1, default=str)
    for k in ('K1', 'K2', 'K3', 'K4', 'C1', 'C2'): print(k, out[k])
    print('K5', {k: v for k, v in out['K5'].items() if k != 'e2e'}, 'e2e ok', sum(r[1] for r in e2e), '/', len(e2e))
    print('ALL_MET', out['ALL_MET'], out['seconds'], 's')


if __name__ == '__main__':
    main()
