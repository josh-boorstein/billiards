"""[Deposit] TGT, Remark 9.6 (the (RS)^5 row of its record); also a library of other TGT scripts. Its record (data/) is checked by
run_tgt.py; run_tgt.py --full re-runs it. Paper: TGT = "Perpendicular beams in right triangles: above G = 1/4, every staying cell
of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on" (in preparation).
Research name: probes/s1129_tree_threshold.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any) and this paragraph.

s1129 — queue `s1127-e`: the PANEL THRESHOLD of the K = −1 tree cells, as WORD REGIONS (not cells at the same G).

PRE-REGISTERED (s1129, written before the full run; a scratch look at |W| ≤ 3 preceded it — 40/40 at m* = 2h_top + 2 with e free,
data/scratch/s1129/wide.py, and 120/120 end-to-end words, e2e.py).
  Object. For a [TG-FAREY] address W (letters S, R, T) the G > ½ staying word tok(W(B)) = σ_W(Z)·F ([TREE-SUBST], §s1128 (2)) in
  letters (1, 2h)(0, 2h + 2ε) ([TOK-ROT]); h_top := the highest token start height. Its panel-m WORD REGION R_m(W) = {(e, s) : the
  fan_cons constraints of the word hold at α = π/(2m + e)} (`s1125_word_region_census.Word.interval`, e ∈ (0, 2) FREE — never the
  T_G edge of the cell, [CPRIME-063] ↓s1125, memory *compare word regions, not same G*). m*(W) := least m with R_m(W) ≠ ∅.
  The (¼, ½) partner cell C(W) ([J-AFFINE] (W)): word (1, 0)·φ(tok-letters)·(0, 0), φ(k₁, k₂) = (1 − k₁, k₂ + 2k₁), for addresses
  whose T_G e-edge lies in e′ ∈ (1, 3/2) (so the partner G = 1 − G′ ∈ (¼, ½)).
  Claims. (K1) m*(W) = 2h_top + 2 for every address |W| ≤ 6 (1093 cells) — label ADMISSIBILITY alone (top label 2h_top + 2 <
  m + e/2 for some e < 2), no further binding constraint. (K2) monotone: R_m(W) ≠ ∅ for every m ∈ [m*, m* + 12] ∪ {64, 256}.
  (K3) m*(C(W)) = 2h_top + 3 (top label e + 2h_top + 2 < m + e/2 with e > ½) for every partner cell of (K1)'s set.
  (K4) instrument end to end: the finite orbit (`finite_word`) launched at the midpoint of the widest slice of R_m reproduces the word
  letter for letter, m ∈ {m*, m* + 1}, both families: 100 %.
  Controls. (C1) MUST FIRE: random token words (U/Z/D height walks h ≥ 0 closing at the first D at height 0, same length range) that
  are NOT tree words (R_∞ = ∅ on the whole e-grid, i.e. not T_G words) — predicted EMPTY at m = 256 in ≥ 90 %, and violating
  (K1)'s law (empty at 2h_top + 2) in ≥ 50 %. Could it come out otherwise? Yes: if every admissible token word had a finite region,
  (K1) would be a fact about height walks, not about the tree; the control would then pass the law and (K1) would carry no tree content.
  (C2) regression: s1128 (5)'s instrument (e restricted to the T_G edge) reproduces its m* ≠ 2h_top + 2 on ≥ 60/121 of |W| ≤ 4 — the
  change from s1128 is the e-range only.
  ⚠ AMENDED before the full run (s1129, after a |W| ≤ 3 trial showed 2/27 partner cells never alive and 4 failing only at m = 256):
  (K3)'s sample is the partner cells that ARE T_G cells (R_∞(C(W)) ≠ ∅ on the (¼, ½) e-grid, width > 10⁻⁶) — [J-AFFINE] needs the BASE
  staying, and a staying partner does not give that (its ⚠: the base climbs at L′ + 2). The rest are reported as classes: DEGENERATE
  (T_G width in (−10⁻³, 10⁻⁶]: §s1125's Lift class — alive at finite m with width ~ m⁻² and e-support ~10⁻⁵, below the zoom step;
  their (K2) misses get a 40 001-point local grid, `best_fine`, added after the |W| ≤ 4 trial showed 3 grid misses at m ≈ 18–21) and NOT_TG (never expected alive; counted).
  ⚠ AMENDED (s1129, before the full run, on COST not outcome): the full |W| ≤ 6 set is replaced by |W| ≤ 5 in full (364) ⊕ 60 random
  addresses of length 6–8 (seed 11290) ⊕ six deep RS/RSS addresses (up to 5 822 letters). Reason: the iterated-zoom `best` (needed —
  fixed grids called deep live cells dead) makes |W| = 6 cost ~1 h, and an unchunked call was OOM-killed (now chunked, CHUNK_CELLS).
  Usage default maxdepth 5.
  Necessity scope: m < 2h_top + 2 is empty BY THE INSTRUMENT's CONVENTION (a label with cos(xα) ≤ 0 is not a fan_cons step); the
  content of (K1) is SUFFICIENCY — existence at every admissible panel.
OUTCOME (s1129, run 1 of the amended sample, 2 402 s; data/s1129_tree_threshold.json): ALL PRE-REGISTERED ITEMS MET.
  (K1) 430/430 — m*(W) = 2h_top + 2 on |W| ≤ 5 (364), 60 random |W| ∈ {6, 7, 8}, 6 deep RS/RSS (to 5 822 letters).
  (K2) 632/632 (Z-cells ⊕ TG and degenerate partner cells: alive at every m ∈ [m*, m* + 12] ∪ {64, 256}).
  (K3) 175/175 TG partner cells at m* = 2h_top + 3; partner classes tg 175 · degenerate 27 (law 27/27) · not_tg 90 (never alive 0/90).
  (K4) 632/632 end to end. (C1) FIRES: random non-tree token words empty at 256 in 200/200 and at 2h_top + 2 in 200/200.
  (C2) the T_G-edge instrument mismatches 68/121 (pre-registered ≥ 60) — s1128 (5)'s 53/121 was the e-range.
  NOT pre-registered, scratch (data/scratch/s1129/margin*.jsonl, rsmargin.jsonl): the REAL-m death point lies in (2h_top + 1,
  2h_top + 2); margin δ = 2h_top + 2 − m_d positive in every case, δ_min by depth 0.61 / 0.42 / 0.28 / 0.17 / 0.115 (|W| = 1–5),
  0.068 (|W| = 7 sample); along (RS)^k 0.424, 0.174, 0.061, 0.020, 0.0063, 0.0019 (ratio → ~0.30), (RSS)^k 0.323, 0.084, 0.018,
  0.0038 (→ ~0.21) — tight, unproved.
PRIOR ART: §s1128 (5) (the 53/121 "not admissibility alone" — measured at the T_G edge, the artefact (C2) tests); [FOLD-FINITE] (rungs:
  m ≥ 2i + 1 ⊕ s_{i+1} > 0 at fixed G; over G the second clause is a G-shift, [FOLD-FINITE] (3)); [TG-DIGIT] (same-G rung survival,
  a different notion); [TG-FINITE-CLOSED] (n₁ ≤ a₁ at fixed (G, α) — consistent: the alive tree cells sit at different G); [CPRIME-063]
  ↓s1125 (S/Dsp words converge onto R_∞, New words die by 2a₁). rulings.py --grep admissib / "word region" → those; data_index --grep
  threshold / tree → none on this object.
DATA: data_index --grep threshold, tree → none relevant (s319/s515/s397 thresholds are other objects).
Usage: probes/s1129_tree_threshold.py [maxdepth=5]  → data/s1129_tree_threshold.json
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import io, contextlib, itertools, json, math, random, sys, time
import numpy as np

from s1125_word_region_census import finite_word
from s1125_rung_levels import to_word
from s1128_tree_subst import SUB

OUT = 'data/s1129_tree_threshold.json'
EG = np.linspace(0.0005, 1.9995, 2400)
EH = np.linspace(0.5001, 0.9999, 8000)                  # the (1/4, 1/2) zone, for R_inf of the partner cells
HT = {'U': 1, 'Z': 0, 'D': -1}


def tokword(W):
    t = 'Z'
    for L in reversed(W):
        d, pre, suf = SUB[L]; t = pre + ''.join(d[c] for c in t) + suf
    return t


def letters(t):
    h = 0; ks = []
    for c in t + 'D':                                    # the closing F = D at height 0
        ks += [(1, 2 * h), (0, 2 * h + 2)] if c in 'UZ' else [(1, 2 * h), (0, 2 * h)]
        h += HT[c]
    return ks


def h_top(t):
    h = 0; top = 0
    for c in t:
        top = max(top, h); h += HT[c]
    return top


def partner_letters(ks):
    return [(1, 0)] + [(1 - a, b + 2 * a) for a, b in ks] + [(0, 0)]


M3 = {'S': ((1, 1), (0, 1)), 'R': ((1, 0), (2, 1)), 'T': ((1, 1), (2, 1))}


def edge_e(W):
    """T_G e-edge of the address (θ Farey interval → X = 1 + θ → e = 2 − 1/X)."""
    a, b, c, d = 0, 1, 1, 1
    for L in reversed(W):
        (p, q), (r, s) = M3[L]; a, b, c, d = p * a + q * b, r * a + s * b, p * c + q * d, r * c + s * d
    return sorted((2 - 1 / (1 + a / b), 2 - 1 / (1 + c / d)))


CHUNK_CELLS = 4_000_000                                  # letters × e-points per block (~32 MB per array) — memory cap (s1129: an unchunked call was OOM-killed)


def widths(Wd, es, m):
    """chunked over e so that letters × e stays ≤ CHUNK_CELLS."""
    es = np.asarray(es, float); step = max(1, CHUNK_CELLS // max(1, len(Wd.sg)))
    if len(es) <= step: return _widths(Wd, es, m)
    parts = [_widths(Wd, es[i:i + step], m) for i in range(0, len(es), step)]
    return tuple(np.concatenate([p[j] for p in parts]) for j in range(3))


def _widths(Wd, es, m):
    """signed s-width of R_m at each e (vectorised Word.interval); −inf where inadmissible. Returns (width, lo, hi)."""
    k1 = Wd.k1[:, None]; k2 = Wd.k2[:, None]; e = es[None, :]
    x = k1 * e + k2
    if m is None:
        w = 2 * x; c = np.ones_like(x); bad = np.zeros(len(es), bool)
    else:
        al = np.pi / (2 * m + es)[None, :]
        c = np.cos(x * al); bad = (c <= 0).any(axis=0)
        c = np.where(c <= 0, 1.0, c)
        w = 2 / np.tan(al) * np.sin(x * al)
    alt = Wd.alt[:, None]
    pc = alt * np.cumsum(alt * w, axis=0)
    psm = np.concatenate((np.ones((1, len(es))), np.broadcast_to(alt[:-1], (len(alt) - 1, len(es)))))
    pcm = np.concatenate((np.zeros((1, len(es))), pc[:-1]))
    sg = Wd.sg[:, None].astype(float)
    lo = np.zeros(len(es)); hi = np.ones(len(es))
    def add(A, B):                                       # A s + B > 0
        nonlocal lo, hi
        with np.errstate(divide='ignore', invalid='ignore'):
            r = -B / A
        lo = np.maximum(lo, np.where(A > 0, r, -np.inf).max(axis=0))
        hi = np.minimum(hi, np.where(A < 0, r, np.inf).min(axis=0))
    add(sg * psm, sg * pcm)
    ts = -psm / c; tc = (-2 * pcm + w) / (2 * c)
    add(-ts, 1 - tc); add(ts, 1 + tc)
    wd = np.where(bad, -np.inf, hi - lo)
    return wd, lo, hi


def best(Wd, m, es=EG, zoom=True, seeds=4, rounds=12, n=201):
    """max signed s-width of R_m over e. Coarse grid, then ITERATED zoom (×~33 per round) from the `seeds` best separated coarse
    points — a deep cell's e-support (~10⁻⁸ at |W| ≈ 10) is far below any fixed grid step (s1129: fixed-grid scans called live
    cells dead; end-to-end orbits confirmed them alive)."""
    wd, lo, hi = widths(Wd, es, m)
    i = int(np.argmax(wd)); out = (float(wd[i]), float(es[i]), float((lo[i] + hi[i]) / 2))
    if not zoom: return out
    step0 = es[1] - es[0]; picked = []
    for j in np.argsort(wd)[::-1]:
        if not np.isfinite(wd[j]): break
        if all(abs(es[j] - es[k]) > 3 * step0 for k in picked): picked.append(j)
        if len(picked) == seeds: break
    for j in picked:
        a, b = max(1e-7, es[j] - 2 * step0), min(2 - 1e-7, es[j] + 2 * step0)
        for _ in range(rounds):
            eg = np.linspace(a, b, n); w2, l2, h2 = widths(Wd, eg, m); k = int(np.argmax(w2))
            if not np.isfinite(w2[k]): break
            if w2[k] > out[0]: out = (float(w2[k]), float(eg[k]), float((l2[k] + h2[k]) / 2))
            st = (b - a) / (n - 1); a, b = max(1e-7, eg[k] - 3 * st), min(2 - 1e-7, eg[k] + 3 * st)
    return out


def best_fine(Wd, m, es):
    """degenerate (Lift) cells: e-support ~10⁻⁵ — coarse argmax, then a 40 001-point grid on ±0.02 around it."""
    b = best(Wd, m, es, zoom=False)
    eg = np.linspace(max(1e-4, b[1] - 0.02), min(2 - 1e-4, b[1] + 0.02), 40001)
    wd, lo, hi = widths(Wd, eg, m); i = int(np.argmax(wd))
    return float(wd[i]), float(eg[i]), float((lo[i] + hi[i]) / 2)


def first_m(Wd, mmax, mstart=1):
    for m in range(mstart, mmax + 1):
        b = best(Wd, m)
        if b[0] > 0: return m, b
    return None, None


def e2e(Wd, m, b):
    sg, dl, L, st = finite_word(b[2], b[1] / 2, m, 200000)
    return bool(st == 0 and L == len(Wd.sg) and (sg[:L] == Wd.sg).all() and (dl[:L] == Wd.dl).all())


def family(Wd, adm, rec, big=True):
    rec['below_adm_empty'] = best(Wd, adm - 1, zoom=False)[0] <= 0 if adm > 1 else True   # m < adm: empty by convention
    ms, b = first_m(Wd, adm + 40, mstart=max(1, adm - 1))
    rec.update(m_adm=adm, m_star=ms, law=(ms == adm))
    if ms is None: return
    rec['e_star'] = b[1]; rec['w_star'] = b[0]
    later = list(range(ms, ms + 13)) + [64, 256]
    rec['mono_fail'] = [m for m in later if best(Wd, m, zoom=False)[0] <= 0 and best(Wd, m)[0] <= 0
                        and (big or best_fine(Wd, m, EH)[0] <= 0)]
    rec['e2e'] = [e2e(Wd, m, best(Wd, m)) for m in (ms, ms + 1)]


def main():
    maxd = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    t0 = time.time(); rows = []
    rng0 = random.Random(11290)
    sample = [''.join(W) for n in range(maxd + 1) for W in itertools.product('SRT', repeat=n)]
    sample += [''.join(rng0.choice('SRT') for _ in range(rng0.choice((6, 7, 8)))) for _ in range(60)]
    sample += ['RS' * k for k in (4, 5)] + ['RS' * k + 'R' for k in (4, 5)] + ['RSS' * 4, 'RSSRSRSRSRS']
    for n, W in enumerate(sample):
        if True:
            t = tokword(W); ks = letters(t); ht = h_top(t)
            r = {'W': W, 'ntok': len(t), 'h_top': ht, 'edge_e': edge_e(W)}
            z = {}; family(to_word(ks), 2 * ht + 2, z); r['Z'] = z
            e0, e1 = r['edge_e']
            if 1 <= e0 and e1 <= 1.5:
                Wc = to_word(partner_letters(ks)); c = {'tg_w': best(Wc, None, EH)[0]}
                c['cls'] = 'tg' if c['tg_w'] > 1e-6 else ('degenerate' if c['tg_w'] > -1e-3 else 'not_tg')
                family(Wc, 2 * ht + 3, c, big=(c['cls'] != 'degenerate')); r['C'] = c
            rows.append(r)
            if n % 25 == 0: print(f'{n}/{len(sample)} rows, {time.time() - t0:.0f}s', flush=True)
    # (C1) control: random non-tree token words
    rng = random.Random(11291); ctrl = []
    lens = [r['ntok'] for r in rows if r['ntok'] <= 60]
    while len(ctrl) < 200:
        n = rng.choice(lens); h = 0; t = ''
        for _ in range(n):
            c = rng.choice('UZD' if h > 0 else 'UZ'); t += c; h += HT[c]
        t += 'D' * h if h else ''            # descend back to 0 before the closing F
        Wd = to_word(letters(t))
        if best(Wd, None, zoom=False)[0] > 0: continue          # a T_G word — not a control
        ht = h_top(t); adm = 2 * ht + 2
        ctrl.append({'t': t, 'h_top': ht, 'at_adm': best(Wd, adm)[0] > 0, 'at_256': best(Wd, 256)[0] > 0})
    # (C2) regression: s1128 instrument, e on the T_G edge only
    c2 = 0; c2n = 0
    for r in rows:
        if len(r['W']) > 4: continue
        e0, e1 = r['edge_e']; es = np.linspace(e0, e1, 300)[1:-1]; Wd = to_word(letters(tokword(r['W'])))
        ms = next((m for m in range(1, 80) if best(Wd, m, es, zoom=False)[0] > 0), None)
        c2n += 1; c2 += (ms != 2 * r['h_top'] + 2)
    Z = [r['Z'] for r in rows]; Call = [r['C'] for r in rows if 'C' in r]; C = [c for c in Call if c['cls'] == 'tg']
    Dg = [c for c in Call if c['cls'] == 'degenerate']; Nt = [c for c in Call if c['cls'] == 'not_tg']
    summ = {
        'K1': f"{sum(z['law'] for z in Z)}/{len(Z)}",
        'K2': f"{sum(1 for z in Z + C + Dg if z.get('m_star') and not z['mono_fail'])}/{len(Z) + len(C) + len(Dg)}",
        'K3': f"{sum(c['law'] for c in C)}/{len(C)}",
        'partner_classes': f"tg {len(C)} · degenerate {len(Dg)} · not_tg {len(Nt)}",
        'degenerate_law': f"{sum(c['law'] for c in Dg)}/{len(Dg)}",
        'not_tg_ever_alive': f"{sum(c['m_star'] is not None for c in Nt)}/{len(Nt)}",
        'K4': f"{sum(all(z.get('e2e', [False])) for z in Z + C + Dg)}/{len(Z) + len(C) + len(Dg)}",
        'C1_empty_256': f"{sum(not c['at_256'] for c in ctrl)}/{len(ctrl)}",
        'C1_law_violated': f"{sum(not c['at_adm'] for c in ctrl)}/{len(ctrl)}",
        'C2_edge_instrument_mismatch': f"{c2}/{c2n}",
        'seconds': round(time.time() - t0),
    }
    print(json.dumps(summ, indent=1))
    json.dump({'summary': summ, 'rows': rows, 'control': ctrl}, open(OUT, 'w'))


if __name__ == '__main__':
    main()
