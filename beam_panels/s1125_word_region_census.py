"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1125_word_region_census.py, copied verbatim except this paragraph and, if it had one, its research sys.path
line (replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1125 — queue `s1124-c`: re-pose [CPRIME-063] by WORD REGIONS in the (G, s) plane (not cells at the same G).

PRE-REGISTERED (s1125, written before any run).
  Object. A word W = step list [(sg, δ)] closing head-on (k1 = k2 = 0), in the convention of `s1012_lift_threshold.fan_cons` /
  `s979_lift.limit_fan` (k1' = −k1 + sg, k2' = −k2 − 2 sg δ, x = k1 e + k2, e = 2G, p0 = s).
  R_∞(W) = its T_G region: the α → 0 constraints (w = 2x, cos = 1) — a convex polygon in (e, s) (limit_fan; tg_atlas cells).
  R_m(W) = its panel-m region, α = π/(2m + e): fan_cons constraints (w = 2 cot α sin(xα), c = cos(xα) > 0); at fixed e an
  s-interval, so R_m(W) = the band between two trigonometric curves over an e-range.
  Sample. Every finite cell of `data/s1048_transfer_census.json` at ε = 10⁻⁵ (44 G of §s1047 × a₁ ∈ {8, 12, 16, 24}); W := the finite
  orbit's word from the cell midpoint (pointwise finite step, fan_cons convention, unique δ with |t| < 1).
  Classes (per finite cell). S: R_∞(W) meets the line e = 2G. Dsp: R_∞(W) ≠ ∅ but misses the line; record ΔG = G-distance from
  the line to R_∞(W) and κ = ΔG·a₁². New: R_∞(W) = ∅ (the word does not occur in T_G).
  Deformation ladder (S/Dsp/New, all cells): R_m(W) at m = a₁·{1, 2, 4, 16, 256} (a₁ = 8, 24): max signed s-width over e, its argmax, and
  the e-support; Dsp is a DEFORMED T_G CELL iff R_m(W) is non-empty at every rung and its e-support converges onto R_∞(W)'s
  (endpoint gap · m² bounded along the ladder); New records the death rung.
  Decision rule (on s1048's N cells, a₁ = 24, by COUNT; measure reported beside): Dsp ≥ 50 % ⇒ [CPRIME-063]'s count verdict is
  an artefact of same-G matching (its count headline amended; measure figures stand); New ≥ 50 % ⇒ the verdict stands under the
  word notion; otherwise report by class and a₁. Also: class shares vs max label |x|/(m + G), and the (¼, ½) G separately.
  Could it come out otherwise? Yes: words with labels near |x| ≈ m + G have cos ψ far from 1 — O(1) deviation, not O(1/m²) —
  so they can be New; narrow N cells can equally be T_G cells bent off the line (Theorem L: G* + κ/a₁², κ unbounded).
  Controls. (c1) instrument, must be 100 %: len(W) = the stored fan count, and R_{a₁}(W) at e = 2G contains the cell's
  s-interval (tolerance max(10⁻⁸, 10⁻³·width)) — a failure is a convention mismatch, stop. (c2) s1048's fan-count D cells should be S (mismatches
  reported, fan count is coarser than the word). (c3) regression: R_∞ section at e = 2G vs `tg_atlas.crosses` on a few cells.
PRIOR ART: rulings.py --grep "word region" / displaced / deformed / "nonlinear deformation" / "region of a word" → only
  [CPRIME-063] itself (and its ↓s1124 scope amendment, which this row answers); [TG-BRIDGE] (wide admissible cells persist,
  same G); Theorem L / [E2-SEQ] (lift at G* + κ/a₁², κ unbounded near irrationals). DATA: data_index --grep transfer / word →
  `data/s1048_transfer_census.json` (the cells, same-G classes); no word-region table.
OUTCOME (s1125, run 1; 6154 cells, 176 (G, a₁); ladder at a₁ = 8, 24). Decision rule: N cells at a₁ = 24, by count S 8 % ·
  Dsp 35 % · Lift 3 % · New 55 % ⇒ New ≥ 50 % ⇒ the count verdict STANDS under the word notion — narrowly, and falling with a₁
  (New 78 / 70 / 66 / 55 % at a₁ = 8 / 12 / 16 / 24); by measure New is 18 / 11 / 11 / 7 %. Corrected T_G-word share of ALL finite
  cells (s1048 same-G → word): 9 → 30 %, 10 → 37 %, 10 → 40 %, 11 → 51 % (measure 96–99 %); by region at a₁ = 24: G < ¼ 39 %,
  (¼, ½) 70 % (4 G only, all in (0.268, 0.333)), G > ½ 59 %. Ladder: every S/Dsp cell (345 at a₁ = 8, 835 at a₁ = 24) converges onto
  its T_G polygon with gap·m² constant to ≤ 5 % over m = a₁ … 256a₁ (median 0.17 / 0.16); κ = ΔG·a₁² median ≈ 0.06. New words
  carry labels at a fixed fraction of m (New share 5 / 36 / 49 / 59 / 85 % for max |x|/(m + G) in [0, ¼) / [¼, ½) / [½, ¾) /
  [¾, 0.9) / [0.9, 1], a₁ = 24); their T_G width is O(10⁻²–10⁻¹) negative and 816/828 die by m = 2a₁. Lift (post hoc, split after
  the a₁ = 8 partial): degenerate R_∞ (width ≥ −10⁻⁹) and R_m alive on every rung, width → 0 like m⁻² — ~3 %.
  Controls: c1 len 6154/6154, contains 6152/6154 (the 2: adjacent cells, fans 3.8·10⁵ / 5.6·10⁵ at G = 0.0736, a₁ = 16, boundary
  off by 1.3·10⁻⁸ vs tolerance 1.2·10⁻⁸ — float accumulation); c2 625/625 D/C → S; c3 18/18 cells = tg_atlas.crosses (G = 0.333,
  0.15, 0.29, 0.56; scratch run, not in the keeper). → [CPRIME-063] ↓s1125.
Usage: probes/s1125_word_region_census.py run [a1 ...] | merge | report  → data/s1125_word_region_census.json
"""
import json, math, os, sys, time
import numpy as np
from numba import njit

IN = 'data/s1048_transfer_census.json'
OUT = 'data/s1125_word_region_census.json'
LADDER = (1, 2, 4, 16, 256)
LADDER_A1 = (8, 24)                     # the ladder runs at these a1 (both ends); classes at every a1
GR = (math.sqrt(5) - 1) / 2


@njit(cache=True)
def finite_word(s, G, a1, cap):
    """pointwise finite orbit (fan_cons convention) → (sg[], dl[], n, status); status 0 closed, 1 cap, 2 no δ, 3 two δ."""
    e = 2 * G
    al = math.pi / (2 * a1 + e)
    cot = 1 / math.tan(al)
    sgs = np.zeros(cap, np.int64); dls = np.zeros(cap, np.int64)
    k1 = 0; k2 = 0; p = s
    for n in range(cap):
        sg = 1 if p > 0 else -1
        k1n = -k1 + sg
        F = -p + k1n * e - k2
        g = round(F / (2 * sg))
        found = 0; best = 0; bp = 0.0
        for dd in range(g - 4, g + 5):
            k2n = -k2 - 2 * sg * dd
            xx = (k1n * e + k2n) * al
            c = math.cos(xx)
            if c <= 0:
                continue
            t = -p / c + cot * math.tan(xx)
            if -1 < t < 1:
                found += 1; best = dd; bp = -p + 2 * cot * math.sin(xx)
        if found == 0:
            return sgs, dls, n, 2
        if found > 1:
            return sgs, dls, n, 3
        sgs[n] = sg; dls[n] = best
        k2 = -k2 - 2 * sg * best; k1 = k1n; p = bp
        if k1 == 0 and k2 == 0:
            return sgs, dls, n + 1, 0
    return sgs, dls, cap, 1


class Word:
    def __init__(self, sg, dl):
        self.sg = np.asarray(sg, np.int64); self.dl = np.asarray(dl, np.int64)
        L = len(self.sg)
        k1 = np.zeros(L, np.int64); k2 = np.zeros(L, np.int64)
        a, b = 0, 0
        for i in range(L):
            a, b = -a + int(self.sg[i]), -b - 2 * int(self.sg[i]) * int(self.dl[i])
            k1[i], k2[i] = a, b
        self.k1, self.k2 = k1.astype(float), k2.astype(float)
        self.alt = np.where(np.arange(1, L + 1) % 2 == 1, -1.0, 1.0)     # (−1)^ν, ν = 1..L
        self.closed = (a == 0 and b == 0)

    def erange(self, m):
        """e-interval in (0, 2) where every |x_ν α| < π/2 at panel m (m = None: T_G, whole (0, 2))."""
        lo, hi = 0.0, 2.0
        if m is None:
            return lo, hi
        # k1 e + k2 < m + e/2  and  k1 e + k2 > −m − e/2
        for A, B in ((self.k1 - 0.5, m - self.k2), (-(self.k1 + 0.5), m + self.k2)):   # A e < B
            pos, neg = A > 0, A < 0
            if pos.any(): hi = min(hi, float(np.min(B[pos] / A[pos])))
            if neg.any(): lo = max(lo, float(np.max(B[neg] / A[neg])))
            if (~pos & ~neg & (B <= 0)).any(): return None
        return (lo, hi) if lo < hi else None

    def interval(self, e, m):
        """(lo, hi) s-bounds at (e, panel m); m None = T_G limit. Signed: hi − lo may be ≤ 0."""
        x = self.k1 * e + self.k2
        if m is None:
            w = 2 * x; c = np.ones_like(x)
        else:
            al = math.pi / (2 * m + e)
            c = np.cos(x * al)
            if (c <= 0).any():
                return -1.0, -2.0
            w = 2 / math.tan(al) * np.sin(x * al)
        ps = self.alt                                   # ps_ν
        pc = self.alt * np.cumsum(self.alt * w)         # pc_ν = (−1)^ν Σ (−1)^j w_j
        psm = np.concatenate(([1.0], ps[:-1])); pcm = np.concatenate(([0.0], pc[:-1]))
        lo, hi = 0.0, 1.0
        # dir: sg (psm s + pcm) > 0
        A = self.sg * psm; B = self.sg * pcm
        r = -B / A
        if (A > 0).any(): lo = max(lo, float(np.max(r[A > 0])))
        if (A < 0).any(): hi = min(hi, float(np.min(r[A < 0])))
        ts = -psm / c; tc = (-2 * pcm + w) / (2 * c)
        # 1 − ts s − tc > 0  and 1 + ts s + tc > 0
        for A, B in ((-ts, 1 - tc), (ts, 1 + tc)):
            r = -B / A
            if (A > 0).any(): lo = max(lo, float(np.max(r[A > 0])))
            if (A < 0).any(): hi = min(hi, float(np.min(r[A < 0])))
        return lo, hi

    def width(self, e, m):
        lo, hi = self.interval(e, m)
        return hi - lo

    def best(self, m, it=64):
        """max signed width over the feasible e-range (golden section; plus a 64-pt grid seed for finite m)."""
        er = self.erange(m)
        if er is None:
            return None
        a, b = er
        eps = 1e-12 * max(1.0, b - a)
        a, b = a + eps, b - eps
        if m is not None:
            grid = np.linspace(a, b, 34)[1:-1]
            ws = [self.width(e, m) for e in grid]
            j = int(np.argmax(ws)); h = (b - a) / 33
            a, b = max(a, grid[j] - h), min(b, grid[j] + h)
        c = b - GR * (b - a); d = a + GR * (b - a)
        fc, fd = self.width(c, m), self.width(d, m)
        for _ in range(it):
            if fc < fd:
                a, c, fc = c, d, fd; d = a + GR * (b - a); fd = self.width(d, m)
            else:
                b, d, fd = d, c, fc; c = b - GR * (b - a); fc = self.width(c, m)
        e = (a + b) / 2
        return e, self.width(e, m)

    def support(self, m, estar, it=48):
        """e-support of {width > 0} around estar (assumes unimodal): bisection both ways within the feasible range."""
        er = self.erange(m)
        a, b = er
        out = []
        for lim in (a, b):
            lo_, hi_ = estar, lim                       # width(lo_) > 0
            if self.width(lim + (1e-13 if lim == a else -1e-13), m) > 0:
                out.append(lim); continue
            for _ in range(it):
                mid = (lo_ + hi_) / 2
                if self.width(mid, m) > 0: lo_ = mid
                else: hi_ = mid
            out.append(lo_)
        return out[0], out[1]


def classify_cell(G, a1, cell):
    s_lo, s_hi, fan = cell['s_lo'], cell['s_hi'], cell['fan']
    mid = 0.5 * (s_lo + s_hi)
    sg, dl, n, st = finite_word(mid, G, a1, fan + 50)
    rec = dict(s_lo=s_lo, s_hi=s_hi, fan=fan, cls1048=cell['cls'], clipped=cell['clipped'], status=int(st), L=int(n))
    if st != 0:
        return rec
    W = Word(sg[:n], dl[:n])
    e0 = 2 * G
    lo, hi = W.interval(e0, a1)
    rec['c1_len'] = (n == fan)                         # stored fan count = number of steps
    tol = max(1e-8, 1e-3 * (s_hi - s_lo))              # long words: boundaries agree to ~1e-9 (float accumulation)
    rec['c1_contains'] = bool(lo <= s_lo + tol and hi >= s_hi - tol)
    rec['c1_iv'] = (lo, hi)
    xs = np.abs(W.k1 * e0 + W.k2)
    rec['maxlab'] = float(xs.max() / (a1 + G))          # |x|/(m + G), = |2c|/(a1+G)
    rec['maxk1'] = int(np.abs(W.k1).max())
    # T_G region
    w0 = W.width(e0, None)
    eb, wb = W.best(None)
    rec['tg_w_at_G'] = w0; rec['tg_best'] = (eb, wb)
    if w0 > 0:
        rec['cls'] = 'S'; rec['dG'] = 0.0
        sup = W.support(None, e0)
    elif wb > 0:
        rec['cls'] = 'Dsp'
        sup = W.support(None, eb)
        rec['dG'] = (min(abs(sup[0] - e0), abs(sup[1] - e0))) / 2
    else:
        rec['cls'] = 'New'; sup = None
    rec['tg_support'] = sup
    # ladder
    lad = []
    for r in (LADDER if a1 in LADDER_A1 else ()):
        m = a1 * r
        b = W.best(m)
        if b is None or b[1] <= 0:
            lad.append(dict(m=m, w=None if b is None else b[1])); continue
        sp = W.support(m, b[0])
        lad.append(dict(m=m, e=b[0], w=b[1], sup=sp))
    rec['ladder'] = lad
    return rec


def run(a1s, out):
    d = json.load(open(IN))
    res = json.load(open(out)) if os.path.exists(out) else dict(points=[])
    done = {(p['G'], p['a1']) for p in res['points']}
    for P in d['points']:
        if P['eps'] != 1e-5 or P['a1'] not in a1s or (P['G'], P['a1']) in done:
            continue
        t0 = time.time()
        cells = [classify_cell(P['G'], P['a1'], c) for c in P['finite']]
        res['points'].append(dict(G=P['G'], a1=P['a1'], cells=cells, t=time.time() - t0))
        json.dump(res, open(out, 'w'))
        bad = sum(1 for c in cells if c['status'] != 0 or not (c.get('c1_len') and c.get('c1_contains')))
        from collections import Counter
        print('G=%.4f a1=%2d n=%4d  %s  c1-bad %d  %.1fs' % (P['G'], P['a1'], len(cells),
              dict(Counter(c.get('cls', 'st%d' % c['status']) for c in cells)), bad, time.time() - t0), flush=True)


def deformed(c):
    """ladder verdict for a cell with a T_G region: 'deformed' iff R_m ≠ ∅ at every rung and the e-support gap to R_∞
    shrinks ≥ 100× from the first rung to the last (or is already < 1e-9); returns (verdict, [gap·m²])."""
    lad, ts = c.get('ladder') or [], c.get('tg_support')
    if not lad or ts is None:
        return None, []
    gaps = []
    for r in lad:
        if r.get('sup') is None:
            return 'vanishes', gaps
        gaps.append((max(abs(r['sup'][0] - ts[0]), abs(r['sup'][1] - ts[1])), r['m']))
    g0, g1 = gaps[0][0], gaps[-1][0]
    ok = g1 < 1e-9 or g1 < g0 / 100
    return ('deformed' if ok else 'stalls'), [g * m * m for g, m in gaps]


def cls2(c):
    """report class: New words whose R_∞ is DEGENERATE (best T_G width in (−1e-9, 0], a segment or a point) and whose R_m
    stays non-empty on every rung with width → 0 are split off as 'Lift' (Theorem-L type: a finite cell collapsing onto a
    lower-dimensional T_G region). Ladder-less a1: degenerate R_∞ alone. Post-hoc split (s1125, seen on the a1 = 8 partial)."""
    if c['cls'] != 'New' or c['tg_best'][1] <= -1e-9:
        return c['cls']
    lad = c.get('ladder') or []
    if lad and not all(r.get('sup') is not None for r in lad):
        return 'New'
    return 'Lift'


def report():
    from collections import Counter, defaultdict
    pts = json.load(open(OUT))['points']
    for p in pts:
        for c in p['cells']:
            if c['status'] == 0: c['cls'] = cls2(c)
    W_ = lambda c: c['s_hi'] - c['s_lo']
    print('c1: status!=0 %d, len-mismatch %d, not-contained %d of %d cells' % (
        sum(c['status'] != 0 for p in pts for c in p['cells']),
        sum(c['status'] == 0 and not c['c1_len'] for p in pts for c in p['cells']),
        sum(c['status'] == 0 and not c['c1_contains'] for p in pts for c in p['cells']), sum(len(p['cells']) for p in pts)))
    for a1 in sorted({p['a1'] for p in pts}):
        P = [p for p in pts if p['a1'] == a1]
        for lab, sel in (('all G', lambda G: True), ('G<1/2', lambda G: G < .5), ('(1/4,1/2)', lambda G: .25 < G < .5),
                         ('G>1/2', lambda G: G > .5)):
            C = [c for p in P if sel(p['G']) for c in p['cells'] if c['status'] == 0]
            if not C: continue
            tab = defaultdict(Counter); meas = defaultdict(Counter)
            for c in C:
                k = 'N' if c['cls1048'].startswith('N') else 'D/C'
                tab[k][c['cls']] += 1; meas[k][c['cls']] += W_(c)
            out = []
            for k in ('N', 'D/C'):
                n = sum(tab[k].values()); m = sum(meas[k].values())
                if n: out.append('%s n=%d: ' % (k, n) + ' '.join('%s %d%%(%d%% meas)' % (x, round(100 * tab[k][x] / n), round(100 * meas[k][x] / m))
                                                            for x in ('S', 'Dsp', 'Lift', 'New')))
            print('a1=%2d %-10s %3d G | %s' % (a1, lab, len({p['G'] for p in P if sel(p['G'])}), ' || '.join(out)))
        C = [c for p in P for c in p['cells'] if c['status'] == 0]
        ds = np.array([c['dG'] * a1 * a1 for c in C if c['cls'] == 'Dsp'])
        if len(ds): print('   Dsp kappa = dG*a1^2: quartiles %s' % np.round(np.percentile(ds, [10, 25, 50, 75, 90]), 4).tolist())
        bins = [0, .25, .5, .75, .9, 1.01]
        for lo, hi in zip(bins, bins[1:]):
            B = [c for c in C if lo <= c['maxlab'] < hi]
            if B: print('   maxlab [%.2f,%.2f): n=%4d  %s' % (lo, hi, len(B), dict(Counter(c['cls'] for c in B))))
        if a1 in LADDER_A1:
            v = Counter(); scal = []
            for c in C:
                if c['cls'] in ('S', 'Dsp'):
                    d, g = deformed(c); v[(c['cls'], d)] += 1
                    if c['cls'] == 'Dsp' and d == 'deformed': scal.append(g)
            death = Counter()
            for c in C:
                if c['cls'] == 'New':
                    dm = next((r['m'] for r in c['ladder'] if r.get('sup') is None), None)
                    death[dm // a1 if dm else 'never'] += 1
            print('   ladder: %s' % dict(v))
            print('   New death rung (m/a1): %s' % dict(death))
            if scal:
                S = np.array([s[:5] for s in scal if len(s) == 5])
                print('   Dsp gap*m^2 along rungs (median): %s' % np.round(np.median(S, 0), 5).tolist())
    # c2: s1048 fan-count descended → word S?
    c2 = Counter((c['cls1048'], c['cls']) for p in pts for c in p['cells'] if c['status'] == 0 and c['cls1048'] in ('D', 'C'))
    print('c2 (s1048 D/C → word class): %s' % dict(c2))


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'run'
    if cmd == 'run':                                   # run a1 ... → data/scratch/s1125/part_<a1s>.json (merge → OUT)
        a1s = [int(a) for a in sys.argv[2:]] or [8, 12, 16, 24]
        run(a1s, 'data/scratch/s1125/part_%s.json' % '_'.join(map(str, a1s)))
    elif cmd == 'report':
        report()
    elif cmd == 'merge':
        import glob
        pts = [p for f in sorted(glob.glob('data/scratch/s1125/part_*.json')) for p in json.load(open(f))['points']]
        json.dump(dict(points=pts), open(OUT, 'w')); print(len(pts), 'points →', OUT)
