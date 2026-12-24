"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1132_partner_iet.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1132 — queue `s1131-c`: the (¼, ½) [J-AFFINE] PARTNER cells at finite panels ARE the G > ½ staircase IET, read at the EVEN
reflection — [PARTNER-IET] — and what that does and does not give for [TREE-THRESH]'s partner clause.

PRE-REGISTERED (s1132, written before this file's full run; scratch data/scratch/s1132/ found every item: partner1.py (the
generalised-point guess: NOT exact, 48 + 3 514 disagreements), partner2.py (dual IET with the launch clip only: 1 181 mismatches,
all at the close), partner_dbg.py (the close fed a NEGATIVE point), partner3.py (both clips: 0 / 436 800), rung_dbg.py (rungs)).
  Objects. Panel m, e = e_C in (½, 1) (the (¼, ½) zone), al = pi/(2m + e), U_y = sin(y al)/sin al, gaps g_h = U_{2h+1} − U_{e+2h−1},
  f_h = U_{e+2h+1} − U_{2h+1} (the same formulas as [STAIR-IET], now at e < 1). Partner word of the tree word W: (1, 0)·phi(tok
  letters)·(0, 0), phi(k1, k2) = (1 − k1, k2 + 2k1) ([J-AFFINE] (W); s1129 `partner_letters`). DUAL GAPS gamma* := (g*_h, f*_h) =
  (f_h, g_{h+1}); delta := U_{1−e} = −U_{e−1} > 0.
  Claims. (P1) [PARTNER-IET]: the partner region's s-slice (s1129 instrument `widths`, s1125 Word.interval) equals
  (lo − off, hi − off), off = U_3 − U_{e−1} − U_{e+1}, where (lo, hi) = the [STAIR-IET] FORMAL interval of tok(W) at gamma*
  intersected with launch y > f*_0 + delta and close y + c* < g*_0 − delta (c* the close shift at gamma*) — both empty, or both
  ends to 1e−9 — for ALL |W| <= 5 (364) × m in {2H + 3, 2H + 4, 2H + 8, 40} × 250 e: 100 %.
  (P2) SYMMETRIC CLIP: on every alive point of (P1) the interval is symmetric about C* = (L*_0 − c*)/2 (to 1e−10), so where the
  delta clip binds it is (0, 2(B_0' − ...)) in s — concretely lo_s = 0 and hi_s = 2·centre_s: 100 %.
  (P3) RUNGS ([FOLD-FINITE], PROVED, independent): the rung W_i = partner of R^{i−1}(B) (token word U^{i−1} Z D^{i−1}) has slice
  (max(s_{i+1}, 0), s_i + min(s_{i+1}, 0)), s_i the [FOLD-FINITE] closed form — so it is alive iff s_i + s_{i+1} > 0 — for i =
  1..6, m in [2i + 1, 2i + 14], 300 e: 100 % against `widths` (both empty, or both ends to 1e−9).
  (P4) DUAL VALIDITY: on the partner panels used (m >= 2H + 3, e in (½, 1)) f_h <= g_h at every level h <= H + 1: 100 % (the
  dual IET's pieces are the stated ones; reported with the margin).
  (P5) END TO END: for 24 alive (W, m, e) — 12 with the delta clip binding — the s1125 finite ORBIT launched at the predicted
  midpoint reproduces the partner word letter for letter, and launched just outside the predicted interval (inside (0, 1)) does
  not: 100 % both.
  Controls (MUST FIRE). (C1) no delta clips: (P1) fails on >= 1 point. (C2) launch clip only (no close clip): (P1) fails on >= 1
  point. Could it come out otherwise? Yes — the close clip is the claim's time-reversal half; if the close never fed a negative
  point (as for e > 1, B_{−1} > 0) (C2) would pass. (C3) the PRIMAL gaps (g_h, f_h) in place of gamma*: (P1) fails on >= 1 point.
OUTCOME (s1132, run 1, 39 s; data/s1132_partner_iet.json): ALL PRE-REGISTERED ITEMS MET. (P1) 364 000/364 000 (alive 2 652)
  · (P2) symmetric 2 652/2 652, delta clip binding on 518 alive points, every one (0, 2·centre) · (P3) rungs 25 200/25 200 (alive
  7 568: full 6 084, CLIPPED 1 484 — the regime past [FOLD-FINITE]'s s_{i+1} > 0) · (P4) f_h <= g_h on 437 280 level checks, min
  margin 0.0019 · (P5) 24/24 inside, 24/24 outside rejected (12 clipped) · controls FIRE: (C1) 2 628, (C2) 978, (C3) 2 652.
PRIOR ART: [J-AFFINE] (§s1126 (3): labels translated by e; J on the formula as (al, e) -> (al, 2 − e) — partner1.py shows that
  generalised-point reading is NOT exact for regions); [TREE-RHO] (a) (§s1128: every (¼, ½) staying cell off s > 4G − 1 is a
  partner); [FOLD-FINITE] (§s1125 (2): rungs, hypotheses m >= 2i + 1 and s_{i+1} > 0); [CLIP-RUNG] (§s1126: the c_even = 1 mod 4
  base fold cell = a top rung CLIPPED at s = 0, cell (0, C)); [STAIR-IET], [TREE-CELL] (this session). rulings.py --grep dual /
  "even reflection" / "time reversal" -> other objects; "clipped" -> [CLIP-RUNG] via the ledger only.
DATA: data_index.py --grep partner, rung -> none on this object (s1129 rows are the instrument's classes, read here as input).
Usage: probes/s1132_partner_iet.py -> data/s1132_partner_iet.json
"""
import io, contextlib, itertools, json, math, random, time
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    from s1129_tree_threshold import tokword, letters, h_top, widths, partner_letters
    from s1125_rung_levels import to_word
    from s1125_word_region_census import finite_word
    from s1131_tree_thresh_proof import word_interval
    from s1132_tree_cell import close_shift

OUT = 'data/s1132_partner_iet.json'


def Ufun(e, m):
    al = math.pi / (2 * m + e); sa = math.sin(al); return al, (lambda y: math.sin(y * al) / sa)


def partner_slice(t, e, m, H, mode='both', primal=False):
    """predicted s-slice (lo_s, hi_s) and the star centre in s."""
    al, U = Ufun(e, m)
    g = [U(2 * h + 1) - U(e + 2 * h - 1) for h in range(H + 4)]; f = [U(e + 2 * h + 1) - U(2 * h + 1) for h in range(H + 3)]
    gs, fs = (g[:H + 3], f[:H + 3]) if primal else (f[:H + 3], g[1:H + 3] + [0.0])
    d = U(1 - e); lo, hi = word_interval(t, gs, fs); c = close_shift(t, gs, fs)
    if mode in ('both', 'launch'): lo = max(lo, fs[0] + d)
    if mode == 'both': hi = min(hi, gs[0] - d - c)
    off = U(3) - U(e - 1) - U(e + 1); Cy = (gs[0] + fs[0] - c) / 2
    return lo - off, hi - off, Cy - off


def s_rung(i, e, al):
    return (4 / math.tan(al) * math.sin(i * al) * math.sin(e * al / 2) * math.cos((i - 1 + e / 2) * al) - math.sin((2 * i - 1) * al)) / math.sin(al)


def agree(w1, l1, lo, hi):
    w2 = hi - lo
    return (w1 <= 1e-12 and w2 <= 1e-12) or (abs(w1 - w2) < 1e-9 and abs(l1 - lo) < 1e-9)


def main():
    t0 = time.time(); rng = random.Random(11323); out = {}
    words5 = [''.join(W) for n in range(6) for W in itertools.product('SRT', repeat=n)]
    st = dict(n=0, alive=0, bad=0, c1=0, c2=0, c3=0, sym_bad=0, clip_alive=0, clip_shape_bad=0)
    alive_pts = []
    for W in words5:
        t = tokword(W); H = h_top(t); Wc = to_word(partner_letters(letters(t)))
        for m in (2 * H + 3, 2 * H + 4, 2 * H + 8, 40):
            es = np.linspace(0.5002, 0.9998, 250); wd, wl, wh = widths(Wc, es, m)
            for e, w1, l1, h1 in zip(es, wd, wl, wh):
                lo, hi, Cs = partner_slice(t, e, m, H); st['n'] += 1; st['bad'] += not agree(w1, l1, lo, hi)
                st['c1'] += not agree(w1, l1, *partner_slice(t, e, m, H, mode='none')[:2])
                st['c2'] += not agree(w1, l1, *partner_slice(t, e, m, H, mode='launch')[:2])
                st['c3'] += not agree(w1, l1, *partner_slice(t, e, m, H, primal=True)[:2])
                if w1 > 1e-12:
                    st['alive'] += 1; st['sym_bad'] += abs((lo + hi) / 2 - Cs) > 1e-10
                    raw = partner_slice(t, e, m, H, mode='none')
                    if raw[0] < lo - 1e-12:
                        st['clip_alive'] += 1; st['clip_shape_bad'] += not (abs(lo) < 1e-12 and abs(hi - 2 * Cs) < 1e-10)
                    alive_pts.append((W, m, float(e), raw[0] < lo - 1e-12))
    out['P1'] = dict(n=st['n'], alive=st['alive'], bad=st['bad'], met=st['bad'] == 0)
    out['P2'] = dict(sym_bad=st['sym_bad'], clip_alive=st['clip_alive'], clip_shape_bad=st['clip_shape_bad'],
                     met=st['sym_bad'] == 0 and st['clip_shape_bad'] == 0 and st['clip_alive'] > 0)
    out['C1'] = dict(fails=st['c1'], fires=st['c1'] > 0); out['C2'] = dict(fails=st['c2'], fires=st['c2'] > 0)
    out['C3'] = dict(fails=st['c3'], fires=st['c3'] > 0)
    # (P3) rungs vs FOLD-FINITE
    n = bad = alv = 0; full = clipped = 0
    for i in range(1, 7):
        t = tokword('R' * (i - 1)); Wc = to_word(partner_letters(letters(t)))
        for m in range(2 * i + 1, 2 * i + 15):
            es = np.linspace(0.5002, 0.9998, 300); wd, wl, wh = widths(Wc, es, m)
            for e, w1, l1, h1 in zip(es, wd, wl, wh):
                al = math.pi / (2 * m + e); a, b = s_rung(i + 1, e, al), s_rung(i, e, al)
                lo, hi = max(a, 0.0), b + min(a, 0.0); n += 1; bad += not agree(w1, l1, lo, hi)
                if w1 > 1e-12: alv += 1; full += a > 0; clipped += a <= 0
    out['P3'] = dict(n=n, alive=alv, alive_full=full, alive_clipped=clipped, bad=bad, met=bad == 0 and clipped > 0)
    # (P4) dual validity f_h <= g_h, h <= H + 1
    nv = viol = 0; worst = 1e9
    for W in words5:
        H = h_top(tokword(W))
        for m in (2 * H + 3, 2 * H + 4, 2 * H + 8, 40):
            for e in np.linspace(0.5002, 0.9998, 60):
                al, U = Ufun(e, m)
                for h in range(H + 2):
                    gh = U(2 * h + 1) - U(e + 2 * h - 1); fh = U(e + 2 * h + 1) - U(2 * h + 1); nv += 1
                    viol += fh > gh + 1e-15; worst = min(worst, gh - fh)
    out['P4'] = dict(n=nv, violations=viol, min_margin=worst, met=viol == 0)
    # (P5) end to end
    rng.shuffle(alive_pts); picked = [p for p in alive_pts if p[3]][:12] + [p for p in alive_pts if not p[3]][:12]; e2e = []
    for W, m, e, clip in picked:
        t = tokword(W); H = h_top(t); Wd = to_word(partner_letters(letters(t))); lo, hi, Cs = partner_slice(t, e, m, H)
        def follows(s):
            sg, dl, Lr, stt = finite_word(s, e / 2, m, 400000)
            return bool(stt == 0 and Lr == len(Wd.sg) and (sg[:Lr] == Wd.sg).all() and (dl[:Lr] == Wd.dl).all())
        w = hi - lo; outs = [s for s in (hi + 0.25 * w, lo - 0.25 * w) if 0 < s < 1]
        e2e.append(dict(W=W, m=m, e=e, clip=clip, inside=follows((lo + hi) / 2), outside_rejected=not any(follows(s) for s in outs),
                        n_out=len(outs)))
    out['P5'] = dict(n=len(e2e), inside=sum(r['inside'] for r in e2e), outside=sum(r['outside_rejected'] for r in e2e), rows=e2e,
                     met=len(e2e) == 24 and all(r['inside'] and r['outside_rejected'] and r['n_out'] > 0 for r in e2e))
    out['ALL_MET'] = all(out[k]['met'] for k in ('P1', 'P2', 'P3', 'P4', 'P5')) and all(out[k]['fires'] for k in ('C1', 'C2', 'C3'))
    out['seconds'] = round(time.time() - t0, 1)
    json.dump(out, open(OUT, 'w'), indent=1, default=float)
    for k in ('P1', 'P2', 'P3', 'P4', 'C1', 'C2', 'C3'): print(k, out[k])
    print('P5', {k: v for k, v in out['P5'].items() if k != 'rows'})
    print('ALL_MET', out['ALL_MET'], out['seconds'], 's')


if __name__ == '__main__':
    main()
