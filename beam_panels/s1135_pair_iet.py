"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1135_pair_iet.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1135 — queue `s1134-b` (K = −1 MAP, phase 1): FINITE-α [TG-PAIRS] — every pair-M visit of a K = −1 leg orbit is the panel's
alternating-window dynamics at a PHASE-SHIFTED Chebyshev profile, i.e. [STAIR-IET] (or its dual) at a generalized cosine profile,
relaunched at each return to the entry label and cut by the ABSOLUTE sign test.

PRE-REGISTERED (s1135, written before this file's run; scratch data/scratch/s1135/pairprof.py, pairprof2.py, pp5.py found every item
at m = 12, 24 on raster climbers — this run uses FRESH panels m = 16, 32, 48 and pointwise-sampled launches).
  OBJECT. Panel m, G in (¼, ½), e = 2G, α = π/(2m + e), U_y = sin(yα)/sin α; the finite step (s1134 `finite_word_wide`): sg = sgn p,
  k1' = −k1 + sg, the label x = k1'e + k2' with p in the window (U_{x−1}, U_{x+1}) (|t| < 1), p' = U_{x+1} + U_{x−1} − p. A pair-M
  VISIT (M >= 1) = a maximal run of consecutive transitions between levels |k1| in {M, M + 1}; its ENTRY label x_e = the first label
  of the run (|k1| = M: entered from below; M + 1: from above); σ := the sign a step needs to stay in the pair (−sgn k1 from below,
  +sgn k1 from above); p̂ := σp; φ := σ x_e; x̃ := σ(x − x_e); ẽ ∈ (0, 2) the class of the odd family mod 2 (≡ ±(2M + 1)e).
  LEMMA (the claim to be written as PROVED; 3 lines): in a visit every step is p̂ ↦ P(x̃+1) + P(x̃−1) − p̂ in the window
  (P(x̃−1), P(x̃+1)) containing p̂, P(y) := U_{φ+y} (U odd: U_{x_e + σy} = σU_{φ+y}), labels x̃ in 2Z ∪ (ẽ + 2Z), and the visit
  continues iff p̂ > 0 at every step (the ABSOLUTE test — T_{G̃}'s own test would be p̂ > P(0)). As α → 0 this is [TG-PAIRS]' ψ_M.
  READING (measured): a CLOSED visit (ending on x_e) split at each return to x̃ = 0 is a chain of T_{G̃}-type staying words — token
  words (ẽ > 1), partner words or the top cell u = (1,0)(0,0) (ẽ < 1) — and each piece's closed-form interval is [STAIR-IET]'s
  `word_interval` at the PROFILE gaps g_h = P(2h+1) − P(ẽ+2h−1), f_h = P(ẽ+2h+1) − P(2h+1) (dual (f, g_{·+1}) for partners)
  = κ_g cos(ph + 2hα), κ_f cos(ph + (2h+1)α), ph = (φ + ẽ/2)α — §s1131 (2)'s generalized profile at phase shifted by φα.
  SAMPLE. m in {16, 32, 48}; G_k = ¼ + ¼(k + φ_g)/40, k = 0..39 (φ_g = golden conjugate); 120 launches s_i = (i + ½)/120 per (G, m);
  keep CLIMBING launches (|k1| > 1 somewhere) whose orbit closes within 4000 hits (the cap biases against long climbers — stated).
  CLAIMS (pass/fail). (K1) every pair visit, both entry directions: the profile propagation (windows ⊕ p̂ > 0 over the visit's
  letters) = the simulator's set of entry points reproducing those letters (bisection, to 1e−9): 100 %. (K2) every closed visit whose
  pieces all parse: the composed closed-form interval (pieces' word_interval pulled back by the landing maps, ∩ the entry window
  (P(−1), P(1))) = the windows-only propagation: 100 %. (K3) parse coverage: >= 97 % of closed visits [scratch ~99 %].
  DESCRIPTIVE / SCORED. (D1) tree words are >= 90 % of the non-u pieces [scratch ~98 %]. Reported: the share of visits where the sign
  cut binds (windows-only ≠ with sign) [scratch 32 %], relaunch chains (>= 2 pieces) [scratch ~20 % of composed], validity of the
  profile gaps at the levels used, by M.
  CONTROLS (MUST FIRE). (C1) phase dropped (P(y) = U_y): propagation ≠ truth on >= 90 % of visits. (C2) T_{G̃}'s shifted test
  (p̂ > P(0) instead of p̂ > 0): ≠ truth on >= 50 % of the visits where the absolute sign binds. Could it come out otherwise? Yes — a
  wrong phase or orientation convention, a sign test other than the absolute one, or pieces that are not T_{G̃} staying words.
PRIOR ART: [TG-PAIRS] (cf_width_laws §s669b: the T_G statement, the shifted level test; "which AK cells the cut cuts" not derived);
  §s1127 (3) [CLIMB-INSERT] (ψ_M: x̃ = σ(x − x_e), ẽ ≡ ±(2M+1)e, top visit = (0,0)·W̃ in 81.5 %, no relaunch r >= 2 in T_G); §s1131
  (2) (generalized cosine profiles, [TREE-GAP]); [STAIR-IET], [PARTNER-IET], [PARTNER-CAP]; s1134 scratch pairiet.py (origin = min
  E label: wrong, 0/150). rulings.py --grep relaunch / "pair visit" / "shifted profile" / "level test" → nothing on this object;
  "phase-shifted" → [NCYL-780] (finite-α renormalization BETWEEN panels is not affine; its scope note leaves "a phase-shifted
  constraint family" untested — here: same panel, same α, the pair dynamics itself).
DATA: data_index.py --grep climb / pair → no stored climber or pair-visit field (only trap notes on unrelated modules).
Usage: probes/s1135_pair_iet.py [run|report]  → data/s1135_pair_iet.json
"""
import io, contextlib, json, math, sys, time, collections
import numpy as np
from numba import njit

with contextlib.redirect_stdout(io.StringIO()):
    from s1134_panel_coverage import finite_word_wide, labels, parse_tok, parse_partner, tree_addr
    from s1131_tree_thresh_proof import word_interval
    from s1129_tree_threshold import h_top

OUT = 'data/s1135_pair_iet.json'
MS = (16, 32, 48)
NG, NS, CAP = 40, 120, 4000
PHI = (math.sqrt(5) - 1) / 2
TOL = 1e-9


@njit(cache=True)
def run_from(p, k1, k2, G, m, n, W, o1, o2):
    """state-started finite orbit, n letters; returns how many were taken (stops on no / two δ)."""
    e = 2 * G; al = math.pi / (2 * m + e); cot = 1 / math.tan(al)
    for i in range(n):
        sg = 1 if p > 0 else -1
        k1n = -k1 + sg; F = -p + k1n * e - k2; g = round(F / (2 * sg)); found = 0; best = 0; bp = 0.0
        for dd in range(g - W, g + W + 1):
            k2n = -k2 - 2 * sg * dd; xx = (k1n * e + k2n) * al; c = math.cos(xx)
            if c <= 0: continue
            t = -p / c + cot * math.tan(xx)
            if -1 < t < 1: found += 1; best = dd; bp = -p + 2 * cot * math.sin(xx)
        if found != 1: return i
        k2 = -k2 - 2 * sg * best; k1 = k1n; p = bp; o1[i] = k1; o2[i] = k2
    return n


def state_before(s, G, m, sg, dl, j):
    """(p, k1, k2) after the first j letters of the orbit from s."""
    e = 2 * G; al = math.pi / (2 * m + e); cot = 1 / math.tan(al); k1 = k2 = 0; p = s
    for i in range(j):
        k1n = -k1 + int(sg[i]); k2n = -k2 - 2 * int(sg[i]) * int(dl[i]); p = -p + 2 * cot * math.sin((k1n * e + k2n) * al); k1, k2 = k1n, k2n
    return p, k1, k2


def truth(p0, k1, k2, G, m, seg):
    n = len(seg); a = np.zeros(n, np.int64); b = np.zeros(n, np.int64)
    def same(p):
        return run_from(p, k1, k2, G, m, n, m + 5, a, b) == n and all(int(a[i]) == seg[i][0] and int(b[i]) == seg[i][1] for i in range(n))
    if not same(p0): return None
    def bis(fi, fo):
        for _ in range(64):
            c = 0.5 * (fi + fo)
            if same(c): fi = c
            else: fo = c
        return 0.5 * (fi + fo)
    return bis(p0, p0 - 2.5), bis(p0, p0 + 2.5)


def visits(lab):
    lv = [abs(a) for a, _ in lab]; V = []
    for j in range(len(lv) - 1):
        pr = min(lv[j], lv[j + 1])
        if V and V[-1][0] == pr: V[-1][2] = j + 1
        else: V.append([pr, j, j + 1])
    return V


def propagate(W, et, P, sign_lo=0.0, sign=True):
    """interval of p̂0 for which the letters W (x̃ = k̃1 ẽ + k̃2) are taken: windows (⊕ p̂ > sign_lo); returns (lo, hi), (a, b)."""
    lo, hi = -9.0, 9.0; a, b = 0.0, 1.0
    for k1, k2 in W:
        x = k1 * et + k2 if k1 else k2
        cons = [(P(x - 1), P(x + 1))] + ([(sign_lo, 9e9)] if sign else [])
        for L, H in cons:
            l2, h2 = ((L - a) / b, (H - a) / b) if b > 0 else ((H - a) / b, (L - a) / b)
            lo, hi = max(lo, l2), min(hi, h2)
        a, b = P(x + 1) + P(x - 1) - a, -b
    return (lo, hi), (a, b)


def composed(W, et, P):
    """closed visit: split at returns to x̃ = 0; closed-form piece intervals pulled back; ∩ entry window. None if a piece won't parse."""
    pieces, cur = [], []
    for L in W:
        cur.append(L)
        if L == (0, 0): pieces.append(cur); cur = []
    g = [P(2 * h + 1) - P(et + 2 * h - 1) for h in range(90)]; f = [P(et + 2 * h + 1) - P(2 * h + 1) for h in range(89)]
    lo, hi = P(-1), P(1); a, b = 0.0, 1.0; kinds = []; valid = True
    for pc in pieces:
        if pc == [(1, 0), (0, 0)]:
            (il, ih), _ = propagate(pc, et, P, sign=False); kinds.append('u')
            l2, h2 = ((il - a) / b, (ih - a) / b) if b > 0 else ((ih - a) / b, (il - a) / b); lo, hi = max(lo, l2), min(hi, h2)
        else:
            t = parse_tok(pc) if et > 1 else parse_partner(pc)
            if t is None: return None
            if et > 1:
                xl, xh = word_interval(t, g, f); B0 = P(et + 1); il, ih = B0 - xh, B0 - xl; gg, ff = g, f
            else:
                gg, ff = f[:88], g[1:89] + [0.0]
                yl, yh = word_interval(t, gg, ff); off = P(3) - P(et - 1) - P(et + 1); il, ih = yl - off, yh - off
            H = h_top(t)
            valid &= all(gg[h] >= -1e-12 for h in range(H + 2)) and all(ff[h] >= gg[h + 1] - 1e-12 for h in range(H + 1))
            ad = tree_addr(t); kinds.append('tree' if isinstance(ad, str) and ad != 'BUDGET' else 'nontree')
            l2, h2 = ((il - a) / b, (ih - a) / b) if b > 0 else ((ih - a) / b, (il - a) / b); lo, hi = max(lo, l2), min(hi, h2)
        for k1, k2 in pc:
            x = k1 * et + k2 if k1 else k2; a, b = P(x + 1) + P(x - 1) - a, -b
    return (lo, hi), kinds, valid


def eq(u, v): return u is not None and v is not None and abs(u[0] - v[0]) < TOL and abs(u[1] - v[1]) < TOL


def visit_row(lab, M, j0, j1, G, m, s, sg_, dl_):
    e = 2 * G; al = math.pi / (2 * m + e); sa = math.sin(al); U = lambda y: math.sin(y * al) / sa
    seg = lab[j0:j1 + 1]; k1e, k2e = seg[0]; x_e = k1e * e + k2e
    if abs(k1e) == M: sig, frm = (-1 if k1e > 0 else 1), 'below'
    elif abs(k1e) == M + 1: sig, frm = (1 if k1e > 0 else -1), 'above'
    else: return dict(kind='entry-bad')
    phi = sig * x_e; P = lambda y: U(phi + y)
    xt = [sig * ((a * e + b) - x_e) for a, b in seg]
    odd = [x for x in xt if abs(x - 2 * round(x / 2)) > 1e-9]; et = (odd[0] % 2.0) if odd else 1.0
    W = [(0, int(round(x))) if abs(x - 2 * round(x / 2)) < 1e-9 else (1, int(round(x - et))) for x in xt[1:]]
    p0, k1s, k2s = state_before(s, G, m, sg_, dl_, j0)            # lab[0] is the launch (0, 0): lab[j0] = after letter j0 − 1
    tr = truth(p0, k1s, k2s, G, m, seg[1:])
    tr = tuple(sorted((sig * tr[0], sig * tr[1]))) if tr else None
    prop, _ = propagate(W, et, P); win, _ = propagate(W, et, P, sign=False); win = (max(win[0], P(-1)), min(win[1], P(1)))
    c1, _ = propagate(W, et, lambda y: U(y))                        # (C1) phase dropped
    c2, _ = propagate(W, et, P, sign_lo=P(0))                       # (C2) T_G̃'s shifted test
    c1 = tuple(sorted((c1[0], c1[1]))); prop_e = (max(prop[0], P(-1)), min(prop[1], P(1)))
    r = dict(kind='closed' if seg[-1] == seg[0] else 'open', frm=frm, M=M, L=len(W), et=et, K1=eq(prop, tr), C1=not eq(c1, tr),
             C2=not eq(c2, tr), binds=not eq(win, prop_e))
    if r['kind'] == 'closed':
        cp = composed(W, et, P)
        if cp is None: r['parsed'] = False
        else: r.update(parsed=True, K2=eq(cp[0], win), kinds=cp[1], valid=cp[2])
    return r


def run():
    t0 = time.time(); rows = []; nl = collections.Counter()
    for m in MS:
        for k in range(NG):
            G = 0.25 + 0.25 * (k + PHI) / NG
            for i in range(NS):
                s = (i + 0.5) / NS
                sg, dl, L, st = finite_word_wide(s, G, m, CAP, m + 5)
                if st != 0: nl[(m, 'capped/unread')] += 1; continue
                lab = [(0, 0)] + labels(sg[:L], dl[:L])
                if max(abs(a) for a, _ in lab) <= 1: continue
                nl[(m, 'climb')] += 1
                for M, j0, j1 in visits(lab):
                    if M == 0: continue
                    r = visit_row(lab, M, j0, j1, G, m, s, sg, dl); r.update(m=m, G=G, s=s); rows.append(r)
        print(f'm = {m}: {time.time() - t0:.0f}s, {len(rows)} visits', flush=True)
    out = dict(MS=MS, NG=NG, NS=NS, CAP=CAP, launches={f'{a}:{b}': v for (a, b), v in nl.items()}, rows=rows, secs=time.time() - t0)
    json.dump(out, open(OUT, 'w')); report(out)


def report(out=None):
    out = out or json.load(open(OUT)); R = out['rows']
    print('launches', out['launches'])
    V = [r for r in R if r['kind'] != 'entry-bad']
    print(f"visits {len(V)} (entry-bad {len(R) - len(V)}); closed {sum(r['kind'] == 'closed' for r in V)}, open {sum(r['kind'] == 'open' for r in V)}; "
          f"from below {sum(r['frm'] == 'below' for r in V)}, above {sum(r['frm'] == 'above' for r in V)}")
    k1 = sum(r['K1'] for r in V); print(f"(K1) propagation = truth: {k1}/{len(V)}")
    Cl = [r for r in V if r['kind'] == 'closed']; Pa = [r for r in Cl if r.get('parsed')]
    print(f"(K2) composed closed-form = windows: {sum(r['K2'] for r in Pa)}/{len(Pa)}   (K3) parsed {len(Pa)}/{len(Cl)} = {len(Pa) / max(len(Cl), 1):.4f} (>= 0.97)")
    pk = collections.Counter(k for r in Pa for k in r['kinds'])
    nu = pk['tree'] + pk['nontree']; print(f"(D1) tree pieces {pk['tree']}/{nu} = {pk['tree'] / max(nu, 1):.4f} of non-u pieces (>= 0.90); u pieces {pk['u']}")
    print(f"(C1) phase dropped ≠ truth: {sum(r['C1'] for r in V)}/{len(V)} (>= 90 %)")
    B = [r for r in V if r['binds']]; print(f"(C2) shifted test ≠ truth on sign-binding visits: {sum(r['C2'] for r in B)}/{len(B)} (>= 50 %);  sign binds on {len(B)}/{len(V)} visits")
    print(f"relaunch chains (>= 2 pieces): {sum(len(r['kinds']) >= 2 for r in Pa)}/{len(Pa)};  profile valid at the levels used: {sum(r['valid'] for r in Pa)}/{len(Pa)}"
          f" (K2 among invalid: {sum(r['K2'] for r in Pa if not r['valid'])}/{sum(not r['valid'] for r in Pa)})")
    for m in out['MS']:
        S = [r for r in V if r['m'] == m]; Sc = [r for r in S if r['kind'] == 'closed']
        print(f"  m = {m}: visits {len(S)}, K1 {sum(r['K1'] for r in S)}, closed parsed {sum(bool(r.get('parsed')) for r in Sc)}/{len(Sc)}, "
              f"max M {max((r['M'] for r in S), default=0)}, binds {sum(r['binds'] for r in S)}")
    bad = [r for r in V if not r['K1']][:5]
    if bad: print('K1 failures', [(r['m'], round(r['G'], 4), round(r['s'], 4), r['M'], r['frm']) for r in bad])


if __name__ == '__main__':
    {'report': report}.get(sys.argv[1] if sys.argv[1:] else 'run', run)()
