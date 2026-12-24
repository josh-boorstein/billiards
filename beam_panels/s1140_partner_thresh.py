"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1140_partner_thresh.py, copied verbatim except this paragraph and, if it had one, its research sys.path
line (replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1140 — queue s1131-c: [TREE-THRESH]'s partner clause, SUFFICIENCY — check of the proof (general_triangles.md §s1140).

CHECK, NOT PRE-REGISTERED: the proof was found on scratch data (data/scratch/s1140/: red.py, shape.py, win.py, arec.py,
jprime.py, delta.py, jdd.py — the 175 s1129 TG words). This keeper re-tests it on a FRESH word set (every tree word with
|W| <= 6 not in s1129's sample, plus random |W| in 7..10), classified by [TG-WINDOW]'s combinatorics, not by s1129's labels.

Items (float, the s1132 recursion; partner cell = data/scratch/s1133 adj_diag.pcell's formula, inlined as `pcell`):
  (K1) reduction: clipped partner cell != empty  <=>  unclipped cell != empty and a_0 > delta   (random e, all classes)
  (K2) identities: delta = (f*_{-1} - g*_{-1})/2 on the panel; Delta = a - D transported by R: +, T: -, S: -(g_{-1}+g_0)/2;
       base Delta_n = kappa_g cos(phi) cos(alpha) (lambda - kappa_n)
  (K3) the proof's WITNESS: for every TG word and m in {2H+3, 2H+4, 2H+8}, the crossing e_1 of kappa*(e) with sup J''(e)
       (or e -> 1/2 if kappa*(1/2) already inside) exists, and the partner cell at e_1 - eps is non-empty
  (K4) the endpoint conditions of the IVT: J''(e) != empty on a 200-point e-grid, inf J''(1/2) < kappa*(1/2), sup J''(1) > 1
CONTROLS (must fire): (C1) {R,T}* words with the base half-line SWAPPED (kappa > lambda for even #T): witness dead;
  (C2) class (i) without the leftmost-S cut: some grid points of J'' carry a dead cell; (C3) USV words with #T(U) even
  (not TG) run through the class-(i) construction: witness dead.
PRIOR ART: §s1131 (3) (main clause, index argument), §s1132 (2)(b),(d), §s1133 (3), [TG-WINDOW]; rulings.py --grep centre distance,
  delta clip, partner threshold, launch bottom -> none.
DATA: data_index.py --grep partner -> other objects (s472, s549, s373).
OUTCOME (s1140, 3.0 s): ALL ITEMS MET — (K1) 5 154/5 154 · (K2) <= 7e-13, base 5e-13 · (K3) witness alive 951/951 (317 TG words x 3 panels)
  · (K4) 951/951. Controls fire: (C1) 68/68 dead · (C2) 1/20 (weak) · (C3) 542/542. (First run reported (K3) dead 601/951: the witness
  sat AT the crossing, where kappa* = sup J'' and the cell is degenerate — an instrument error, fixed by stepping inside J''.)
Usage: probes/s1140_partner_thresh.py -> data/s1140_partner_thresh.json
"""
import io, contextlib, itertools, json, math, random, sys, time
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    from s1131_tree_thresh_proof import irho, rho
    from s1129_tree_threshold import tokword, h_top

OUT = 'data/s1140_partner_thresh.json'


def stages(W, al, ph0, kg, kf):
    lam = 2 * math.cos(al); st = [(kg, kf, ph0)]
    for L in W:
        if L == 'S': kf = kf - lam * kg
        elif L == 'R': kg, kf = lam * kg - kf, kg; ph0 += al
        else: kg, kf = kf - lam * kg, kg; ph0 += al
        st.append((kg, kf, ph0))
    return st


def lev(s, al, h): return s[0] * math.cos(s[2] + 2 * h * al), s[1] * math.cos(s[2] + (2 * h + 1) * al)


def dual0(e, m):
    al = math.pi / (2 * m + e); sa = math.sin(al)
    return al, e * al / 2 + al, 2 * math.sin(e * al / 2) / sa, 2 * math.sin((1 - e / 2) * al) / sa   # [PARTNER-IET] gamma*


def pcell(W, e, m, clip=True):
    al, ph, kg, kf = dual0(e, m); st = stages(W, al, ph, kg, kf); n = len(W)
    U = lambda y: math.sin(y * al) / math.sin(al); d = U(1 - e) if clip else 0.0
    g0, f0 = lev(st[n], al, 0); g1, _ = lev(st[n], al, 1); L0 = g0 + f0
    lo, hi = max(f0, g0 + g1), min(L0, 2 * g0 + g1); c = -(g0 + g1)
    if n == 0: lo = max(lo, f0 + d); hi = min(hi, g0 - c - d)
    for i in range(n - 1, -1, -1):
        L = W[i]; G0, F0 = lev(st[i], al, 0); G1, _ = lev(st[i], al, 1)
        if L == 'S': lo, hi, c = lo + g0 + g1, hi + g0 + g1, c - g0 - g1
        elif L == 'R': lo, hi = lo + G0 - g0, hi + G0 - g0
        else:
            K = 2 * G0 + L0 + f0; lo, hi = K - hi, K - lo; c = g0 - c - 2 * G0 - L0 - f0
        g0, g1, f0 = G0, G1, F0; L0 = g0 + f0
        dd = d if i == 0 else 0.0
        lo = max(lo, f0 + dd, -c); hi = min(hi, L0, g0 - c - dd)
    off = U(3) - U(e - 1) - U(e + 1)
    return lo - off, hi - off


def a_and_delta(W, al, ph, kg, kf):
    """a_0 by the transport (S, R keep; T: a -> g0(image) - a), D(P_0), and the Delta trace."""
    st = stages(W, al, ph, kg, kf); n = len(W)
    g0, f0 = lev(st[n], al, 0); g1, _ = lev(st[n], al, 1); gm1, fm1 = lev(st[n], al, -1)
    a = (2 * g0 + g1 - f0) / 2; Dl = (2 * g0 + g1 - f0 - fm1 + gm1) / 2
    for i in range(n, 0, -1):
        L = W[i - 1]
        if L == 'T': a = lev(st[i], al, -1)[1] - a; Dl = -Dl
        elif L == 'S': Dl -= (lev(st[i], al, -1)[0] + lev(st[i], al, 0)[0]) / 2
    gm1, fm1 = lev(st[0], al, -1)
    return a, (fm1 - gm1) / 2, Dl, st


def cls_of(W):
    if 'S' not in W: return 'RT'
    U = W[:W.index('S')]; return 'i' if U.count('T') % 2 else 'out'


def Jdd(W, e, m, swap=False, no_s_cut=False):
    """the proof's sufficient kappa*-set J''(e) at the generalized panel m' = m - 1 (None if empty)."""
    al = math.pi / (2 * m + e); mp = m - 1; lam = 2 * math.cos(al)
    H = sum(c in 'RT' for c in W); k = mp - 2 - H
    lo, hi = irho(k, al), lam + rho(mp - H - 1, al)
    if 'S' not in W:
        even = W.count('T') % 2 == 0
        if even != swap: hi = min(hi, lam)
        else: lo = max(lo, lam)
        if lo >= hi: return None
    jS = W.index('S') if 'S' in W else -1
    for idx in range(len(W) - 1, -1, -1):
        L = W[idx]
        if L == 'S':
            if idx == jS and not no_s_cut: lo = max(lo, irho(k + 2, al))
            if lo >= hi: return None
            lo, hi = lo + lam, hi + lam
        else:
            lo = max(lo, irho(k + 2, al))
            if lo >= hi: return None
            if L == 'T': lo, hi = lam + 1 / hi, lam + 1 / lo
            else: lo, hi = lam - 1 / lo, lam - 1 / hi
            k += 1
    return lo, hi


def kstar(e, m): al = math.pi / (2 * m + e); return math.sin((1 - e / 2) * al) / math.sin(e * al / 2)


def witness(W, m, **kw):
    """the IVT point: e near 1/2 if kappa*(1/2) in J'', else the crossing of kappa* with sup J''."""
    e0 = 0.5 + 1e-9; J = Jdd(W, e0, m, **kw)
    if J is not None and J[0] < kstar(e0, m) < J[1]: return e0
    F = lambda e: (lambda J: None if J is None else J[1] - kstar(e, m))(Jdd(W, e, m, **kw))
    a, b = 0.5 + 1e-9, 1 - 1e-9
    if F(b) is None or F(b) <= 0 or (F(a) is not None and F(a) > 0): return None
    for _ in range(120):
        c = (a + b) / 2; v = F(c)
        if v is None: return None
        a, b = (a, c) if v > 0 else (c, b)
    # at the crossing itself kappa* = sup J'' (a degenerate cell); step right and keep the point of largest relative margin
    best, eb = 0.0, None
    for u in np.logspace(-12, 0, 240):
        e = b + (1 - 1e-9 - b) * u; J = Jdd(W, e, m, **kw)
        if J is None: continue
        ks = kstar(e, m); mg = min(ks - J[0], J[1] - ks) / (J[1] - J[0])
        if mg > best: best, eb = mg, e
    return eb


def alive(W, e, m): lo, hi = pcell(W, e, m); return hi - lo > 1e-13


def main():
    t0 = time.time(); rng = random.Random(11400)
    old = {r['W'] for r in json.load(open('data/s1129_tree_threshold.json'))['rows']}
    words = [''.join(w) for n in range(7) for w in itertools.product('SRT', repeat=n) if ''.join(w) not in old]
    words += [''.join(rng.choice('SRT') for _ in range(rng.randint(7, 10))) for _ in range(150)]
    words = sorted(set(words)); out = {'n_words': len(words)}
    # (K1), (K2)
    k1 = [0, 0]; k2 = 0.0; k2b = 0.0
    for W in words:
        H = h_top(tokword(W))
        for _ in range(6):
            m = rng.choice([2 * H + 3, 2 * H + 4, 2 * H + 8, 40]); e = rng.uniform(0.501, 0.999)
            al, ph, kg, kf = dual0(e, m); a, D, Dl, st = a_and_delta(W, al, ph, kg, kf)
            dl = math.sin((1 - e) * al) / math.sin(al)
            lo, hi = pcell(W, e, m); A, B = pcell(W, e, m, clip=False)
            lhs = hi - lo > 1e-12; rhs = (B - A > 1e-12) and a > dl + 1e-12
            k1[0] += 1; k1[1] += lhs != rhs
            k2 = max(k2, abs(D - dl), abs((a - D) - Dl), abs((A + B) / 2 + dl - a))
            n = len(W); kn = st[n][1] / st[n][0]
            g0, f0 = lev(st[n], al, 0); g1, _ = lev(st[n], al, 1); gm1, fm1 = lev(st[n], al, -1)
            k2b = max(k2b, abs((2 * g0 + g1 - f0 - fm1 + gm1) / 2 - st[n][0] * math.cos(st[n][2]) * math.cos(al) * (2 * math.cos(al) - kn)))
    out['K1'] = {'tested': k1[0], 'mismatch': k1[1]}; out['K2'] = {'max_err': k2, 'base_formula_err': k2b}
    print('(K1) reduction: %d tested, %d mismatches | (K2) identities %.1e, base %.1e' % (k1[0], k1[1], k2, k2b), flush=True)
    # (K3), (K4), controls
    tg = [W for W in words if cls_of(W) in ('i', 'RT')]; outw = [W for W in words if cls_of(W) == 'out']
    k3 = {'cases': 0, 'no_witness': 0, 'dead': 0}; k4 = {'cases': 0, 'fail': 0}; fails = []
    c1 = [0, 0]; c2 = [0, 0]; c3 = [0, 0]
    for W in tg:
        H = h_top(tokword(W))
        for m in (2 * H + 3, 2 * H + 4, 2 * H + 8):
            k3['cases'] += 1; e1 = witness(W, m)
            if e1 is None: k3['no_witness'] += 1; fails.append((W, m, 'nowit')); continue
            if not alive(W, e1, m): k3['dead'] += 1; fails.append((W, m, e1))
            k4['cases'] += 1
            ne = all(Jdd(W, e, m) is not None for e in np.linspace(0.5 + 1e-9, 1 - 1e-9, 200))
            J1, J2 = Jdd(W, 0.5 + 1e-9, m), Jdd(W, 1 - 1e-9, m)
            ok = ne and J1 is not None and J1[0] < kstar(0.5 + 1e-9, m) and J2 is not None and J2[1] > 1
            k4['fail'] += not ok
            if m == 2 * H + 3:
                if cls_of(W) == 'RT':
                    ew = witness(W, m, swap=True); c1[0] += 1; c1[1] += ew is None or not alive(W, ew, m)
                else:
                    for e in np.linspace(0.5005, 0.9995, 120):
                        J = Jdd(W, e, m, no_s_cut=True)
                        if J and J[0] < kstar(e, m) < J[1]: c2[0] += 1; c2[1] += not alive(W, e, m)
    for W in outw:
        H = h_top(tokword(W)); m = 2 * H + 3
        ew = witness(W, m); c3[0] += 1; c3[1] += ew is None or not alive(W, ew, m)
    out.update(K3=k3, K4=k4, C1={'cases': c1[0], 'dead': c1[1]}, C2={'points': c2[0], 'dead': c2[1]},
               C3={'cases': c3[0], 'dead_or_none': c3[1]}, fails=fails[:20], seconds=round(time.time() - t0, 1))
    print('(K3) witness', k3, '| (K4)', k4, flush=True)
    print('(C1) swapped base: %d/%d dead | (C2) no leftmost-S cut: %d/%d grid points dead | (C3) OUT class: %d/%d dead/none'
          % (c1[1], c1[0], c2[1], c2[0], c3[1], c3[0]))
    json.dump(out, open(OUT, 'w'), indent=1); print('->', OUT, out['seconds'], 's')


if __name__ == '__main__':
    main()
