"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1134_panel_coverage.py, copied verbatim except this paragraph and, if it had one, its research sys.path
line (replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1134 — queue `s1133-d` (K = −1 MAP, phase 0): WHOLE-PANEL COVERAGE — at finite panels m, the share of the K = −1 leg whose
cells have a PROVED exact region, and the residue by family.

PRE-REGISTERED (s1134, written before this file's full run; scratch data/scratch/s1134/ found every item: explore.py (zone readings,
the s < 0 mirror), classify.py (classifier, m = 24, 40 grid G), tparse.py (iterative parser), addr_look.py, timing.py, snp.py).
  OBJECT. Panel m, G in (¼, 1), e = 2G, al = pi/(2m + e); the finite leg partition = `s676_n1.propagate(G, m, lo, 1, drop = 1e−6)`
  with lo = 0 for G < ½ (the part (B_{−1}, 0) is the MIRROR of (0, −B_{−1}): the step map is odd under (p, k1, k2) -> −(p, k1, k2);
  checked as (K2)) and lo = B_{−1} = s0(G, m) for G > ½. Each cell's word = the pointwise finite orbit at its midpoint (s1125
  finite_word), labels (k1, k2). READINGS, by zone (a word may parse both ways; the zone decides):
    G > ½: TOKEN reading (s1129 `letters`: pairs (1, 2h)(0, 2h + 2) = U/Z, (1, 2h)(0, 2h) = D, closing D at height 0).
    G < ½: PARTNER reading (s1129 `partner_letters`: (1, 0) · (1 − a, b + 2a) · (0, 0)); the 2-letter word (1, 0)(0, 0) is the top
           cell `u` (rung (0, 0)).
  FAMILIES. PROVED exact region (the cell is that region's slice, by a PROVED ⊕ AUDITED theorem):
    T:tree — token word with a tree address ([TREE-CELL], `s1132_tree_cell.cell`, s = B_0 − IET coordinate);
    P:tree — partner of a tree word ([PARTNER-IET], `s1132_partner_iet.partner_slice`); subtag rung0 = address in R* (level-0
             rungs, [FOLD-FINITE]) vs deeper (higher [RUNG-LEVELS] levels, V-ladder rungs, other partners);
    P:u    — the top cell (s_1, 1) ([FOLD-FINITE], `s_rung(1)`).
  RESIDUE: T:UD / P:UD (token / dual word with a UD factor: no tree word has one), T:other / P:other (UD-free, not tree — none
    expected), climb (k1 leaves {0, 1}; s1127's visit structure: `simple` = one top visit, pair 0 visited twice, monotone ascent,
    one-step intermediate visits — the C1 shape WITHOUT s1127's single-W̃ test; else `multi`), stay-other (k1 in {0, 1}, neither
    reading), unread (finite_word status != 0: no δ / two δ / cap — an instrument residue, not a family).
  The tree parser here is ITERATIVE (`tree_addr`): each of σ_S, σ_R, σ_T (s1128 SUB) decodes deterministically (S: Z-prefix, blocks
  UZ/DZ/Z; R: every Z inside a UZD; T: Z…Z, blocks UZ/ZD/UZD); depth-first over {S, R, T} with strict shortening. Scratch: round
  trip 3280/3280 (|W| <= 7), agrees with s1132 treeparse on 3000/3000 random walks, a 752 543-token word in 0.08 s (treeparse
  overflows the C stack near 3 300 tokens).
  SAMPLE. Zone lo: G_k = ¼ + ¼(k + φ)/48, zone hi: G_k = ½ + ½(k + φ)/48 (k = 0..47, φ = golden ratio conjugate: a structured grid,
  not random); m in {12, 24, 48, 96}. Reported per (zone, m): mean leg share per family (leg = 1 − lo), cell counts, per-G
  quartiles of the PROVED share; zone lo also split by c₂ mod 4 (σ = 4(½ − G) = [0; c₁, c₂, …]).
  CLAIMS (pass/fail). (K1) every PROVED-family cell equals its theorem's formula interval to 1e−8: 100 %. (K2) mirror: at the zone-lo
  G, m = 24, propagate on (B_{−1}, 0) gives exactly the reflections of the cells of (0, −B_{−1}) clipped at B_{−1} (endpoint sets
  equal to 1e−9, both drop 1e−6), on >= 90 % of G (a sliver dropped on one side only can break a G). (K3) tiling: cells disjoint,
  Σ widths + dropped = leg to 1e−9, every (G, m). (K4) unread measure <= 1e−3 of the leg (zone mean) at every m.
  DESCRIPTIVE PREDICTIONS (scored, stated to be able to fail): (D1) m = 24: PROVED share mean >= 0.95 (zone hi), >= 0.85 (zone lo)
  [scratch on a coarser grid: 0.976, 0.913]; (D2) RESIDUE share (mean) at m = 96 <= at m = 24 in each zone; (D3) zone lo: >= 70 % of
  the climb measure sits at c₂ ≡ 2, 3 (mod 4).
  CONTROLS (MUST FIRE). (C1) each PROVED cell's formula evaluated at the WRONG panel m + 1 mismatches the cell on >= 90 % of PROVED
  cells (the formula check can fail). (C2) the parser on 3000 random closed U/Z/D walks (seed 11341) accepts <= 5 % as tree
  (it does not accept everything). Could the census come out otherwise? Yes — UD / climber families could carry a large or
  m-growing share, and the formulas could disagree with the partition where zones clip (they did not in scratch).
PRIOR ART: rulings.py --grep "leg measure" -> [CPRIME-063] (↓s1100: T_G-descended cells carry 85–89 % of the leg below ½; ↓s1125: by
  word regions T_G words are 96–99 % of the measure — a T_G-word classification, not a PROVED-region one); "coverage" / "base split" /
  "residue census" / "whole panel" -> other objects or none. Ledger: §s1125 (9) (`s1125_rung_coverage`: rungs alone ~85 % of the
  (¼, ½) leg, median), §s1126 (0) (base piece split S/Dsp/New), §s1132 (3)(iii) (UD turns at the cap level). NEW here: both zones,
  every cell classified by the theorem that gives its exact region, with the formula checked cell by cell.
⚠ AMENDED after run 1's m = 48 (K4 FAIL: unread 1.5 % / 0.66 % of the leg, zones lo / hi; m = 12, 24: 0): s1125 `finite_word` searches
  δ only in ±4 around the T_G rounding, too narrow at m >= 48 (diagnosed data/scratch/s1134/wide.py: three failing cells read in
  full at ±8, word length = fan count). The reader is now `finite_word_wide` (±(m + 5), uniqueness kept), rows carry the fan count
  nf, a word is `unread` also if its length != nf, and `reread` re-classifies ONLY run 1's unread rows (the partitions stand).
⚠ AMENDED (s1134, mid-run, user-agreed re-tiering): non-tree staying words (UD / other) — every such cell at m = 12, 24 equals
  the plain IET word interval (scratch: 579/579 to 1e−8) — are tiered: T2 = G > ½ ([STAIR-IET] has no tree hypothesis: PROVED),
  T3 = G < ½ partners ([PARTNER-IET] is STATED for tree words at m >= 2H + 3; 150/192 such cells sit at m = 2H + 2, the cap:
  PENDING a cap extension); T4 = climbers ⊕ stay-other (no exact region). (K5) every non-tree staying cell equals its IET interval
  (rows carry iet_ok, H); `reread` processes unread ⊕ non-tree rows.
OUTCOME run 1 (s1134, 1 755 s ⊕ controls; then `reread`, 1 862 rows): (K2) 48/48 · (K3) 384/384, 0 capped · (C1) 4 308/4 308 fire
  · (C2) 38/3000 (1.3 %) — controls fire. (K4) run 1 FAIL (unread 1.6 % at m = 48: the ±4 reader, amended above); after `reread`
  3·10⁻⁸ — MET. (K1) 4 262/4 308: ALL 46 misses have word length L >= 2·10⁵ (472 such proved cells; 0 misses below), off by
  1–2·10⁻⁸; a 40-digit recomputation of the word's own constraint interval (data/scratch/s1134/hp_check.py) agrees with the FORMULA
  to <= 10⁻⁹ and not with `propagate` on 4/4 — float drift of propagate's cut points over 0.5–2.8·10⁶ reflections, not a theorem
  exception. (K5) non-tree staying cells = IET interval: all but 6 (L >= 2.2·10⁶, measure 6·10⁻⁶, same drift). Scored: (D1) MET
  (hi 0.991, lo 0.902); (D2) MET (lo residue 0.098 -> 0.085, hi 0.009 -> 0.000); (D3) FAILED — 40 % of the climb measure at
  c₂ ≡ 2, 3 (c₂ ≡ 1 carries as much: the climb strip is c₁ = 1, c₂ in {1, 2}). TIERS (mean leg share, m = 12 / 24 / 48 / 96): zone hi
  T1 0.978 / 0.991 / 0.998 / 1.000, T2 the rest; zone lo T1 0.883 / 0.902 / 0.911 / 0.915, T3 (cap partners) 0.036 / 0.019 / 0.010 /
  0.006, T4 (climbers) 0.081 / 0.079 / 0.079 / 0.080. → general_triangles.md §s1134 (1).
DATA: data_index.py --grep coverage / rung / partner / tree -> data/s1125_rung_coverage.json (rung chain only, (¼, ½)); none on
  the whole panel.
Usage: probes/s1134_panel_coverage.py [run|report]  -> data/s1134_panel_coverage.json
"""
import io, contextlib, json, math, random, sys, time, collections
import numpy as np
from numba import njit

with contextlib.redirect_stdout(io.StringIO()):
    from s676_n1 import propagate, s0
    from s1125_word_region_census import finite_word
    from s1129_tree_threshold import letters, partner_letters, h_top
    from s1132_tree_cell import cell as tree_cell
    from s1132_partner_iet import partner_slice, s_rung
    from s1125_rung_coverage import cf_digits
    from s1131_tree_thresh_proof import panel_gaps, word_interval

OUT = 'data/s1134_panel_coverage.json'
MS = (12, 24, 48, 96)
NG = 48
PHI = (math.sqrt(5) - 1) / 2
DROP = 1e-6
PROVED = ('T:tree', 'P:tree', 'P:u')
NONTREE = ('T:UD', 'T:other', 'P:UD', 'P:other')


# ---------------------------------------------------------------- words and readings
@njit(cache=True)
def finite_word_wide(s, G, a1, cap, W):
    """s1125 finite_word with the δ search window ±W (s1125 uses ±4 around the T_G rounding: too narrow at m >= 48, amendment)."""
    e = 2 * G; al = math.pi / (2 * a1 + e); cot = 1 / math.tan(al)
    sgs = np.zeros(cap, np.int64); dls = np.zeros(cap, np.int64)
    k1 = 0; k2 = 0; p = s
    for n in range(cap):
        sg = 1 if p > 0 else -1
        k1n = -k1 + sg; F = -p + k1n * e - k2; g = round(F / (2 * sg))
        found = 0; best = 0; bp = 0.0
        for dd in range(g - W, g + W + 1):
            k2n = -k2 - 2 * sg * dd; xx = (k1n * e + k2n) * al; c = math.cos(xx)
            if c <= 0: continue
            t = -p / c + cot * math.tan(xx)
            if -1 < t < 1:
                found += 1; best = dd; bp = -p + 2 * cot * math.sin(xx)
        if found == 0: return sgs, dls, n, 2
        if found > 1: return sgs, dls, n, 3
        sgs[n] = sg; dls[n] = best; k2 = -k2 - 2 * sg * best; k1 = k1n; p = bp
        if k1 == 0 and k2 == 0: return sgs, dls, n + 1, 0
    return sgs, dls, cap, 1


def labels(sg, dl):
    a = b = 0; out = []
    for s, d in zip(sg, dl):
        a, b = -a + int(s), -b - 2 * int(s) * int(d); out.append((a, b))
    return out


def parse_tok(ks):
    """token word t with letters(t) == ks, else None."""
    if not ks or len(ks) % 2: return None
    hs, eps = [], []
    for i in range(0, len(ks), 2):
        (a1, b1), (a2, b2) = ks[i], ks[i + 1]
        if a1 != 1 or a2 != 0 or b1 % 2 or b2 not in (b1, b1 + 2): return None
        hs.append(b1 // 2); eps.append(b2 - b1)
    t = []
    for i in range(len(hs)):
        if eps[i] == 0: t.append('D')
        elif i + 1 < len(hs) and hs[i + 1] == hs[i] + 1: t.append('U')
        elif i + 1 < len(hs) and hs[i + 1] == hs[i]: t.append('Z')
        else: return None
    if t[-1] != 'D': return None
    t = ''.join(t[:-1])
    return t if letters(t) == ks else None


def parse_partner(ks):
    if len(ks) < 4 or ks[0] != (1, 0) or ks[-1] != (0, 0): return None
    t = parse_tok([(1 - a, b - 2 * (1 - a)) for a, b in ks[1:-1]])
    return t if t is not None and partner_letters(letters(t)) == ks else None


def _dec(L, t):
    n = len(t); out = []; i = 0
    if L == 'S':
        if not t.startswith('Z'): return None
        i = 1
        while i < n:
            c = t[i]
            if c == 'Z': out.append('Z'); i += 1
            elif i + 1 < n and t[i + 1] == 'Z': out.append(c); i += 2
            else: return None
    elif L == 'R':
        while i < n:
            if t.startswith('UZD', i): out.append('Z'); i += 3
            elif t[i] == 'Z': return None
            else: out.append(t[i]); i += 1
    else:
        if n < 2 or t[0] != 'Z' or t[-1] != 'Z': return None
        i = 1; n -= 1
        while i < n:
            if t.startswith('UZD', i) and i + 3 <= n: out.append('Z'); i += 3
            elif t.startswith('UZ', i) and i + 2 <= n: out.append('U'); i += 2
            elif t.startswith('ZD', i) and i + 2 <= n: out.append('D'); i += 2
            else: return None
    p = ''.join(out)
    return p if p and len(p) < len(t) else None


def tree_addr(t, budget=200000):
    """tree address W (tokword(W) == t) of a token word, iteratively; None if not a tree word; 'BUDGET' if undecided."""
    stack = [(t, '')]; seen = set(); k = 0
    while stack:
        s, a = stack.pop(); k += 1
        if k > budget: return 'BUDGET'
        if s == 'Z': return a
        if s in seen: continue
        seen.add(s)
        for L in 'TRS':
            p = _dec(L, s)
            if p is not None: stack.append((p, a + L))
    return None


def visits(lv):                                     # s1127_climb_insert.visits
    out = []
    for j in range(len(lv) - 1):
        pr = min(lv[j], lv[j + 1])
        if out and out[-1][0] == pr: out[-1][2] = j + 1
        else: out.append([pr, j, j + 1])
    return out


def climb_shape(ks):
    lv = [abs(a) for a, _ in ks]; V = visits(lv); top = max(v[0] for v in V)
    pairs = [v[0] for v in V]; up = pairs[:pairs.index(top)]
    simple = (sum(v[0] == top for v in V) == 1 and pairs.count(0) == 2 and up == list(range(len(up)))
              and all(v[2] - v[1] == 1 for v in V if 0 < v[0] < top))
    return top, simple


# ---------------------------------------------------------------- formulas
def formula(fam, t, addr, e, m):
    al = math.pi / (2 * m + e)
    if fam == 'P:u': return s_rung(1, e, al), 1.0
    if fam == 'P:tree':
        a, b, _ = partner_slice(t, e, m, h_top(t)); return a, b
    a, b, *_ = tree_cell(addr, e, m); B0 = math.sin((e + 1) * al) / math.sin(al)
    return B0 - b, B0 - a


def iet_interval(t, G, m):
    """the plain staircase-IET word interval in s: [STAIR-IET] (G > ½) or [PARTNER-IET]'s dual reading (G < ½), for ANY token word."""
    e = 2 * G; al = math.pi / (2 * m + e)
    if G < 0.5:
        a, b, _ = partner_slice(t, e, m, h_top(t)); return a, b
    g, f = panel_gaps(e, m, h_top(t) + 3); a, b = word_interval(t, g, f); B0 = math.sin((e + 1) * al) / math.sin(al)
    return B0 - b, B0 - a


def close(x, y, tol=1e-8): return abs(x[0] - y[0]) < tol and abs(x[1] - y[1]) < tol


# ---------------------------------------------------------------- census at one (G, m)
def cell_row(G, m, lo, hi, nf, k1):
    e = 2 * G
    sg, dl, L, stt = finite_word_wide(0.5 * (lo + hi), G, m, (nf + 10) if nf else 10_000_000, m + 5)
    ks = labels(sg[:L], dl[:L]); fam = None; t = None; addr = None; extra = {}
    if stt != 0 or (nf and L != nf): fam = 'unread'
    elif G < 0.5:
        if ks == [(1, 0), (0, 0)]: fam = 'P:u'
        else:
            t = parse_partner(ks)
            if t is not None:
                addr = tree_addr(t)
                fam = 'P:tree' if isinstance(addr, str) and addr != 'BUDGET' else ('P:UD' if 'UD' in t else 'P:other')
                if fam == 'P:tree': extra['rung0'] = set(addr) <= {'R'}
    else:
        t = parse_tok(ks)
        if t is not None:
            addr = tree_addr(t)
            fam = 'T:tree' if isinstance(addr, str) and addr != 'BUDGET' else ('T:UD' if 'UD' in t else 'T:other')
    if fam is None:
        if max(abs(a - 0.5) for a, _ in ks) > 1: top, simple = climb_shape(ks); fam = 'climb'; extra.update(top=top, simple=simple)
        else: fam = 'stay-other'
    if fam in NONTREE:
        extra['H'] = h_top(t); extra['iet_ok'] = bool(close(iet_interval(t, G, m), (lo, hi)))
    if fam in PROVED:
        k1['n'] += 1
        if not close(formula(fam, t, addr, e, m), (lo, hi)): k1['bad'] += 1
        try: k1['c1'] += not close(formula(fam, t, addr, e, m + 1), (lo, hi))
        except Exception: k1['c1'] += 1
    return dict(lo=lo, hi=hi, nf=nf, fam=fam, L=len(ks), addr=(addr[:120] if isinstance(addr, str) else None),
                alen=(len(addr) if isinstance(addr, str) else None), tlen=(len(t) if t else None), **extra)


def reread():
    """AMENDMENT step: re-classify ONLY run 1's `unread` rows with the wide reader (the partitions stand; (K3) passed)."""
    out = json.load(open(OUT)); n = fixed = 0
    for r in out['runs']:
        for i, x in enumerate(r['rows']):
            if x['fam'] != 'unread' and x['fam'] not in NONTREE: continue
            n += 1; y = cell_row(r['G'], r['m'], x['lo'], x['hi'], x.get('nf'), r['K1']); y['reread'] = True
            fixed += y['fam'] != 'unread'; r['rows'][i] = y
    out['reread'] = dict(n=n, fixed=fixed); json.dump(out, open(OUT, 'w'))
    print(f'reread: {n} rows (unread ⊕ non-tree staying) re-read; {fixed} of them not unread now'); report(out)


def census(G, m):
    e = 2 * G; lo0 = 0.0 if G < 0.5 else s0(G, m)
    c, st = propagate(G, m, lo0, 1.0, 2_000_000, 3_000_000_000, DROP)
    dropped = float(c[-1, 1]) if len(c) and c[-1, 0] == -1 else 0.0
    cells = sorted((float(a), float(b), int(nf)) for a, b, nf, _ in c if a != -1)
    rows = []; k1 = dict(n=0, bad=0, c1=0)
    for lo, hi, nf in cells: rows.append(cell_row(G, m, lo, hi, nf, k1))
    widths = sum(r['hi'] - r['lo'] for r in rows)
    disjoint = all(rows[i]['hi'] <= rows[i + 1]['lo'] + 1e-12 for i in range(len(rows) - 1))
    return dict(G=G, m=m, st=int(st), lo0=lo0, leg=1.0 - lo0, dropped=dropped, tiling=bool(disjoint and abs(widths + dropped - (1 - lo0)) < 1e-9),
                K1=k1, rows=rows)


def mirror(G, m):
    z = s0(G, m)
    cn, _ = propagate(G, m, z, 0.0, 2_000_000, 3_000_000_000, DROP)
    cp, _ = propagate(G, m, 0.0, -z, 2_000_000, 3_000_000_000, DROP)
    en = sorted({round(float(x), 9) for a, b, _, _ in cn if a != -1 for x in (a, b)})
    ep = sorted({round(max(-float(x), z), 9) for a, b, _, _ in cp if a != -1 for x in (a, b)})
    return len(en) == len(ep) and all(abs(a - b) < 1e-9 for a, b in zip(en, ep))


def c2(G):
    d = cf_digits(4 * (0.5 - G)); return d[1] if len(d) > 1 else None


def run():
    t0 = time.time()
    grid = {'lo': [0.25 + 0.25 * (k + PHI) / NG for k in range(NG)], 'hi': [0.5 + 0.5 * (k + PHI) / NG for k in range(NG)]}
    out = dict(grid=grid, MS=MS, drop=DROP, runs=[])
    for m in MS:
        for z in ('lo', 'hi'):
            for G in grid[z]:
                r = census(G, m); r['zone'] = z
                if z == 'lo': r['c2'] = c2(G)
                out['runs'].append(r)
        print(f'm = {m} done, {time.time() - t0:.0f}s', flush=True)
        json.dump(out, open(OUT, 'w'))
    out['K2'] = [mirror(G, 24) for G in grid['lo']]
    rng = random.Random(11341); acc = 0
    for _ in range(3000):
        n = rng.randint(3, 40); h = 0; t = ''
        for _ in range(n):
            ch = rng.choice('UZD' if h > 0 else 'UZ'); t += ch; h += {'U': 1, 'Z': 0, 'D': -1}[ch]
        t += 'D' * h; a = tree_addr(t); acc += isinstance(a, str) and a != 'BUDGET'
    out['C2'] = acc
    out['secs'] = time.time() - t0
    json.dump(out, open(OUT, 'w'))
    report(out)


def report(out=None):
    out = out or json.load(open(OUT)); R = out['runs']
    q = lambda xs: '%.4f / %.4f / %.4f' % tuple(np.percentile(xs, [25, 50, 75])) if xs else '—'
    K1n = sum(r['K1']['n'] for r in R); K1b = sum(r['K1']['bad'] for r in R); C1 = sum(r['K1']['c1'] for r in R)
    print(f"(K1) proved cells matching their formula: {K1n - K1b}/{K1n}   (C1) wrong-panel mismatches {C1}/{K1n} ({C1 / max(K1n, 1):.1%})")
    print(f"(K3) tiling ok: {sum(r['tiling'] for r in R)}/{len(R)}   capped propagate: {sum(r['st'] != 0 for r in R)}")
    if 'K2' in out: print(f"(K2) mirror ok: {sum(out['K2'])}/{len(out['K2'])}   (C2) random walks accepted as tree: {out['C2']}/3000")
    fams = sorted({x['fam'] for r in R for x in r['rows']})
    summ = {}
    for z in ('lo', 'hi'):
        for m in out['MS']:
            S = [r for r in R if r['zone'] == z and r['m'] == m]
            share = {f: [sum(x['hi'] - x['lo'] for x in r['rows'] if x['fam'] == f) / r['leg'] for r in S] for f in fams}
            ncell = {f: sum(1 for r in S for x in r['rows'] if x['fam'] == f) for f in fams}
            proved = [sum(share[f][i] for f in PROVED) for i in range(len(S))]
            drop = [r['dropped'] / r['leg'] for r in S]
            summ[(z, m)] = dict(proved=float(np.mean(proved)), share={f: float(np.mean(share[f])) for f in fams})
            print(f"\n== zone {z}, m = {m} ({len(S)} G): PROVED mean {np.mean(proved):.4f}  quartiles {q(proved)}  min {min(proved):.4f}   dropped {np.mean(drop):.1e}")
            for f in fams:
                if ncell[f]: print(f"     {f:11s} {np.mean(share[f]):.5f}   cells {ncell[f]}")
            if z == 'lo':
                r0 = np.mean([sum(x['hi'] - x['lo'] for x in r['rows'] if x.get('rung0')) / r['leg'] for r in S])
                cs = [x for r in S for x in r['rows'] if x['fam'] == 'climb']
                print(f"     P:tree rung0 {r0:.5f} (rest of P:tree {np.mean(share.get('P:tree', [0])) - r0:.5f}); climb simple {sum(x['hi'] - x['lo'] for x in cs if x['simple']) / len(S):.5f}"
                      f" multi {sum(x['hi'] - x['lo'] for x in cs if not x['simple']) / len(S):.5f}; top pair counts {dict(collections.Counter(x['top'] for x in cs))}")
                for cl in (0, 1, 2, 3):
                    Sc = [r for r in S if r['c2'] is not None and r['c2'] % 4 == cl]
                    if Sc:
                        pr = [sum(x['hi'] - x['lo'] for x in r['rows'] if x['fam'] in PROVED) / r['leg'] for r in Sc]
                        cm = [sum(x['hi'] - x['lo'] for x in r['rows'] if x['fam'] == 'climb') / r['leg'] for r in Sc]
                        print(f"       c2 ≡ {cl}: {len(Sc):2d} G  PROVED mean {np.mean(pr):.4f} min {min(pr):.4f}  climb mean {np.mean(cm):.4f}")
    # TIERS (amendment, s1134): T1 tree-generated (PROVED); T2 non-tree staying, IET formula, G > ½ ([STAIR-IET] as stated: PROVED);
    # T3 non-tree staying partners, IET formula (cap/non-tree extension of [PARTNER-IET]: PENDING); T4 no exact region (climb,
    # stay-other); unread; non-tree with the IET formula FAILING is listed separately (must be empty).
    def tier(x, z):
        f = x['fam']
        if f in PROVED: return 'T1 tree'
        if f in NONTREE:
            if not x.get('iet_ok'): return 'IET-FAIL'
            return 'T2 IET proved' if z == 'hi' else 'T3 IET cap-partner'
        if f == 'unread': return 'unread'
        return 'T4 none'
    print('\nTIERS (mean leg share per G)')
    for z in ('lo', 'hi'):
        for m in out['MS']:
            S = [r for r in R if r['zone'] == z and r['m'] == m]; acc = collections.Counter()
            for r in S:
                for x in r['rows']: acc[tier(x, z)] += (x['hi'] - x['lo']) / r['leg'] / len(S)
            capn = sum(1 for r in S for x in r['rows'] if x['fam'] in NONTREE and 'H' in x and m <= 2 * x['H'] + 2)
            nt = sum(1 for r in S for x in r['rows'] if x['fam'] in NONTREE)
            print(f"  zone {z} m = {m}: " + '  '.join(f'{k} {v:.4f}' for k, v in sorted(acc.items())) + f"   (non-tree at m <= 2H + 2: {capn}/{nt})")
    # scored items
    print('\nSCORE')
    print(f"(D1) m=24 PROVED: hi {summ[('hi', 24)]['proved']:.4f} (>= 0.95)  lo {summ[('lo', 24)]['proved']:.4f} (>= 0.85)")
    for z in ('lo', 'hi'):
        print(f"(D2) zone {z} residue m=24 {1 - summ[(z, 24)]['proved']:.4f} -> m=96 {1 - summ[(z, 96)]['proved']:.4f}")
    S = [r for r in R if r['zone'] == 'lo']
    cm = lambda f: sum(x['hi'] - x['lo'] for r in S if f(r) for x in r['rows'] if x['fam'] == 'climb')
    tot = cm(lambda r: True)
    print(f"(D3) climb measure at c2 ≡ 2,3: {cm(lambda r: r['c2'] is not None and r['c2'] % 4 in (2, 3)) / max(tot, 1e-300):.3f} (>= 0.70)")
    un = {(z, m): summ[(z, m)]['share'].get('unread', 0.0) for z in ('lo', 'hi') for m in out['MS']}
    print(f"(K4) unread (zone mean) max {max(un.values()):.2e} (<= 1e-3)")


if __name__ == '__main__':
    {'report': report, 'reread': reread}.get(sys.argv[1] if sys.argv[1:] else 'run', run)()
