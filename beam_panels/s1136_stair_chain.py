"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1136_stair_chain.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1136 — queue `s1127-b` (K = −1 climbers, phase 2): GENERATE THE WALK OVER PAIRS. Every K = −1 leg orbit at panel m — staying or
climbing, any G in (0, 1) — is an orbit of a CHAIN OF STAIRCASE IETs, one per level pair M, whose parameters are the GATE labels
a_M = −r(Me), b_M = r((M+1)e) = −a_{M+1} (r = representative mod 2 in (−1, 1)): the orbit of the rotation by e. [STAIR-IET] and
[PARTNER-IET] are the M = 0 cases.

PRE-REGISTERED (s1136, written before this file's run; scratch data/scratch/s1136/{gate,cases2,stair,chain,chain_all}.py found every
item: gate 8 301/8 301; random pair systems 19 852/19 852; whole-leg walks 7 186/7 186 at m = 10, 20, 33 — this run uses FRESH m).
  OBJECT. Panel m, e = 2G, α = π/(2m + e), U_y = sin(yα)/sin α, c_u := 2cos α·U_u. The billiard step (s1134 `finite_word_wide`).
  A pair-M visit, σ, p̂ = σp as in [PAIR-PROFILE] (s1135 `visit_row`); the SIGNED label u := σx.
  (A) [GATE-CHAIN] (to be written as PROVED; hand proof in general_triangles §s1136): a pair-M visit has every signed label in
  (a_M + 2N) ∪ (b_M + 2N) (level M ↔ the a-lattice, M + 1 ↔ the b-lattice), entry label a_M from below / b_M from above, and it ends
  exactly at the first fed point p̂ <= 0 — which lies in the window of a_M (→ pair M − 1 from above, p̂ ↦ −p̂; for M = 0 the close)
  or of b_M (→ pair M + 1 from below, p̂ ↦ −p̂).
  (B) [PAIR-STAIR] (to be written as PROVED): the PAIR SYSTEM W(u1, u2) — alternating reflection p ↦ c_u − p in the window
  (U_{u−1}, U_{u+1}) containing p, lattices u1 + 2N and u2 + 2N, ended at the first fed p <= 0 — oriented as (a, b) with
  d* := (b − a) mod 2 in (1, 2), b* := a + d*, A_h = U_{a+2h+1}, B_h = U_{b*+2h+1}, g_h = A_h − B_{h−1}, f_h = B_h − A_h, is
  [STAIR-IET]'s IET on the levels Λ_h = [0, g_h + f_h) (x = q − B_{h−1}) with the BOTTOM RULES:
    case I (b > a; δ = U_{1−b}): arrival at a with p > 0 → x = B_0 − p; entry at b → x = p + δ; level-0 x <= δ exits at b (value
    x − δ); a level-0 D gives r = c_a − (x − δ): r <= 0 exits at a, else arrival at a with p = r.
    case II (b < a): arrival at a with p > B_{−1}: x = B_0 − p; with p < B_{−1}: q = c_b − p, q <= 0 exits at b, else arrival at a
    with p + τ, τ = c_a − c_b; entry at b: r = c_a − p, r <= 0 exits at a, else arrival at a with r; a level-0 D gives
    r = c_a − (x + B_{−1}), same rule.
  (C) [STAIR-CHAIN] (consequence of (A) ⊕ (B); MEASURED here as an end-to-end check): the leg orbit from s is the chain orbit — pair 0
  entered at a_0 = 0 with p̂ = s, each exit handed to the neighbour pair with p̂ ↦ −p̂, ended by an a-exit of pair 0 — and the
  CELL of s is the chain's itinerary cylinder (every IET comparison pulled back to s).
  SAMPLE. m in {14, 28, 44} (fresh); G_k = 0.02 + 0.96(k + φ_g)/36, k = 0..35; 90 launches s_i = (i + ½)/90 per (G, m); billiard cap
  4000 letters (capped launches skipped, counted). (K2) 30 000 random pair systems: m in {6, 18, 30, 52}, e uniform (0, 2), (u1, u2)
  uniform in (−1, 1)², entry gate random, p uniform on the entry window's positive part; seed 1136.
  CLAIMS (pass/fail, 100 % each). (K1) (A) on every visit of every climbing launch. (K2) (B): pair system vs stair-with-bottom-rules,
  same exit gate and exit value (1e−8), on every random case where neither run reaches an inadmissible window (centre·α >= π/2;
  count reported). (K3) (C) walk: the chain's (M, entry side, exit side) sequence = the billiard's, and it closes, on every launch.
  (K4) (C) cell: chain cylinder = the billiard's constraint cell (s1136 scratch bind.cell's windows ⊕ signs), both ∩ (0, 1), to 1e−8,
  on every distinct climber cell.
  CONTROLS (MUST FIRE). (C1) phases dropped (a_M := 0, b_M := r(e) for every M — each pair read as the panel): chain walk ≠ billiard
  on >= 50 % of climbing launches. (C2) case-II loop dropped (q > 0 in the b-window treated as an exit at a): K2 ≠ on >= 1 % of case-II
  cases. (C3) case-I b-strip dropped (no exit at b inside Λ_0): K2 ≠ on >= 1 % of case-I cases. (C4) orientation ignored ((a, b) =
  (u1, u2) as given): K2 ≠ on >= 20 % of the cases where it differs. Could it come out otherwise? Yes — a wrong gate representative,
  a hole outside the gate windows, a bottom rule wrong at either gate, or an IET piece threshold off on an interval (K4).
PRIOR ART: [TG-PAIRS] (cf_width_laws §s669b): in T_G, levels m, m+1 are T_{G_m} shifted by s_m = −mG (any representative), exit tests
  fire only from |Γ| < 1, "a chain of staircases joined at their bottom rectangles" — ARGUED, exit cuts not derived (audit 2.11);
  [PAIR-PROFILE] ⊕ [PAIR-IET] (§s1135 (3): finite-α pair = phase-shifted profile, which phases occur left open); [STAIR-IET] (§s1131
  (1)), [PARTNER-IET] (§s1132 (2): y = s + U_3 − U_{e−1} − U_{e+1}, δ = U_{1−e}); §s671 (finite first pair as a weighted Málaga map;
  hole edge U_{2G−1}: launches below climb at once); §s987 (3) ("every region is a rotation with gates" — the φ-calculus regions, a
  different object). rulings.py --grep gate / "rotation by e" / "signed label" / "entry label" → nothing on this object; "two-lattice"
  → [LIT-064], [LIT-065] (TGS's two-lattice theorems, a different object); "pair chain" → [LIT-037] (staircase literature, no chain).
DATA: data_index.py --grep gate / pair → no stored pair-visit or gate field.
OUTCOME (run 1, 23 s, → data/s1136_stair_chain.json): (K1) 22 414/22 414 visits; (K2) case I 7 269/7 269, case II 22 482/22 482
  (249 inadmissible, skipped); (K3) staying 6 123/6 123, climbing 3 572/3 572 (25 launches capped by the billiard reader, skipped);
  (K4) 736/736 distinct climber cells (min width 3.3e−4). CONTROLS: (C2) loop 3 394/22 482 = 15 % ✓; (C3) strip 2 606/7 269 = 36 % ✓;
  (C1) phases dropped 1 642/3 572 = 46 % — NOT MET (>= 50 % registered): fires, but on the coarse (M, side, out) sequence a short
  0 → 1 → 0 walk survives the wrong phase about half the time; (C4) orientation ignored 2 226/14 829 = 15 % — NOT MET (>= 20 %):
  fires; the wrong orientation still agrees whenever the orbit never uses a piece whose formula depends on it. Both thresholds were
  guesses; neither control is silent. All claims MET.
Usage: probes/s1136_stair_chain.py [run|report]  → data/s1136_stair_chain.json
"""
import io, contextlib, json, math, sys, time, random, collections

with contextlib.redirect_stdout(io.StringIO()):
    from s1134_panel_coverage import finite_word_wide, labels
    from s1135_pair_iet import visits

OUT = 'data/s1136_stair_chain.json'
MS = (14, 28, 44)
NG, NS, CAP = 36, 90, 4000
PHI = (math.sqrt(5) - 1) / 2
TOL = 1e-8
HALF = math.pi / 2


def r(y): return y - 2 * round(y / 2)


class Pt:
    """a quantity v(s) = v + k·(s' − s), k = ±1, with the cylinder (lo, hi) of s' recorded at every comparison."""
    def __init__(self, s): self.cyl = [0.0, 1.0]; self.s = s

    def lt(self, val, t):
        v, k = val; out = v < t; d = t - v      # same outcome at s' iff k(s' − s) < d (out) / > d (not out); s' − s relative to cyl
        lim = self.s + k * d if k > 0 else self.s - d
        if (out and k > 0) or (not out and k < 0): self.cyl[1] = min(self.cyl[1], lim)
        else: self.cyl[0] = max(self.cyl[0], lim)
        return out


def stair(a, b, al, gate, p, P=None, ctl=None, cap=200000):
    """(B): the pair system read as a staircase IET with bottom rules. p = (value, slope); returns (gate, exit (value, slope)) or ('top',)."""
    sa = math.sin(al); U = lambda y: math.sin(y * al) / sa; c = lambda u: 2 * math.cos(al) * U(u)
    if ctl != 'orient' and (b - a) % 2 < 1: a, b = b, a; gate = 'a' if gate == 'b' else 'b'; swapped = True
    else: swapped = False
    sub = 'I' if b > a else 'II'; bs = b if b > a else b + 2
    A = lambda h: U(a + 2 * h + 1); B = lambda h: U(bs + 2 * h + 1)
    g = lambda h: A(h) - B(h - 1); f = lambda h: B(h) - A(h)
    lt = (lambda v, t: P.lt(v, t)) if P else (lambda v, t: v[0] < t)
    neg = lambda v: (-v[0], -v[1]); add = lambda C, v: (C + v[0], v[1]); rev = lambda C, v: (C - v[0], -v[1])
    fin = lambda gt, v: ((('b' if gt == 'a' else 'a') if swapped else gt), v)

    def arrive(p):
        for _ in range(cap):
            if sub == 'I' or not lt(p, B(-1)): return ('x', 0, rev(B(0), p))
            q = rev(c(b), p)
            if not lt(neg(q), 0.0):                                          # q <= 0  ⟺  not (−q < 0)
                return ('exit', 'b', q)
            if ctl == 'loop': return ('exit', 'a', q)
            p = rev(c(a), q)
        return ('top',)

    if gate == 'a': st = arrive(p)
    elif sub == 'I': st = ('x', 0, add(-B(-1), p))
    else:
        rr = rev(c(a), p); st = ('exit', 'a', rr) if not lt(neg(rr), 0.0) else arrive(rr)
    for _ in range(cap):
        if st[0] == 'top': return ('top',)
        if st[0] == 'exit': return fin(st[1], st[2])
        _, h, x = st
        if h == 0 and sub == 'I' and ctl != 'strip' and not lt(neg(x), B(-1)):   # x <= δ  ⟺  not (−x < −δ), δ = −B_{−1}
            return fin('b', add(B(-1), x))
        tok = 'D' if lt(x, g(h)) else ('U' if lt(x, g(h) + g(h + 1)) else 'Z')
        used = {'D': (a + 2 * h, bs + 2 * h - 2), 'U': (a + 2 * h + 2, bs + 2 * h + 2), 'Z': (a + 2 * h + 2, bs + 2 * h)}[tok]
        if max(used) * al >= HALF: return ('top',)
        if tok == 'D':
            if h == 0:
                rr = rev(c(a), add(B(-1), x)); st = ('exit', 'a', rr) if not lt(neg(rr), 0.0) else arrive(rr)
            else: st = ('x', h - 1, add(f(h - 1) - g(h), x))
        elif tok == 'U': st = ('x', h + 1, add(-g(h) + f(h + 1), x))
        else: st = ('x', h, add(-g(h) - g(h + 1), x))
    return ('top',)


def window_map(u1, u2, al, gate, p, cap=200000):
    """the pair system itself: alternating window reflections; ended at the first fed p <= 0."""
    sa = math.sin(al); U = lambda y: math.sin(y * al) / sa
    par = 2 if gate == 'a' else 1
    for _ in range(cap):
        base = u1 if par == 1 else u2
        k = max(0, math.floor((math.asin(min(1.0, p * sa)) / al - base + 1) / 2))
        while U(base + 2 * k + 1) <= p: k += 1
        while k > 0 and U(base + 2 * k - 1) > p: k -= 1
        cu = base + 2 * k
        if cu * al >= HALF: return ('top',)
        p = 2 * math.cos(al) * U(cu) - p
        if p <= 0: return ('a' if par == 1 else 'b', p)
        par = 3 - par
    return ('top',)


def chain(s, G, m, P=None, ctl=None, maxv=20000):
    """(C): the leg orbit as a chain orbit; returns ([(M, side, out)], how)."""
    e = 2 * G; al = math.pi / (2 * m + e); M, side, p = 0, 'lo', (s, 1); seq = []
    for _ in range(maxv):
        aM, bM = (-r(M * e), r((M + 1) * e)) if ctl != 'phase' else (0.0, r(e))
        res = stair(aM, bM, al, 'a' if side == 'lo' else 'b', p, P)
        if res[0] == 'top': return seq, 'top'
        out = 'lo' if res[0] == 'a' else 'hi'; seq.append((M, side, out)); v = res[1]
        if out == 'lo':
            if M == 0: return seq, 'close'
            M, side, p = M - 1, 'hi', (-v[0], -v[1])
        else: M, side, p = M + 1, 'lo', (-v[0], -v[1])
    return seq, 'maxv'


def chain_cell(s, G, m):
    P = Pt(s); seq, how = chain(s, G, m, P)
    return (P.cyl[0], P.cyl[1]) if how == 'close' else None


def billiard(s, G, m):
    sg, dl, L, st = finite_word_wide(s, G, m, CAP, m + 5)
    if st != 0: return None
    return [(0, 0)] + labels(sg[:L], dl[:L]), sg[:L]


def bill_walk(lab):
    out = []
    for M, j0, j1 in visits(lab):
        k1e = lab[j0][0]
        side = 'lo' if (M == 0 and j0 == 0) or (M > 0 and abs(k1e) == M) else 'hi'
        ex = 'lo' if j1 == len(lab) - 1 else ('hi' if max(abs(lab[j1][0]), abs(lab[j1 + 1][0])) > M + 1 else 'lo')
        out.append((M, side, ex))
    return out


def gate_check(lab, e):
    bad = 0; n = 0
    for M, j0, j1 in visits(lab):
        k1e, k2e = lab[j0]
        if M == 0: sig = 1 if j0 == 0 else (1 if k1e > 0 else -1); frm = 'lo' if j0 == 0 else 'hi'
        elif abs(k1e) == M: sig, frm = (-1 if k1e > 0 else 1), 'lo'
        else: sig, frm = (1 if k1e > 0 else -1), 'hi'
        aM, bM = -r(M * e), r((M + 1) * e)
        u = [sig * (q * e + w) for q, w in lab[j0:j1 + 1]]
        inl = lambda x, base: abs((x - base) / 2 - round((x - base) / 2)) < 1e-9 and x > base - 1e-9
        ok = abs(u[0] - (aM if frm == 'lo' else bM)) < 1e-9 and all(inl(x, aM) or inl(x, bM) for x in u)
        if j1 < len(lab) - 1:                                       # exit: last label is a gate, and the next pair's entry is −(it)
            ok &= min(abs(u[-1] - aM), abs(u[-1] - bM)) < 1e-9
        n += 1; bad += not ok
    return n, bad


def bill_cell(s, G, m, lab, sg):
    e = 2 * G; al = math.pi / (2 * m + e); sa = math.sin(al); U = lambda y: math.sin(y * al) / sa
    a, b = 0.0, 1.0; lo, hi = 0.0, 1.0
    for j in range(len(sg)):
        k1, k2 = lab[j + 1]; x = k1 * e + k2
        for Lw, Hw in ((U(x - 1), U(x + 1)), ((0.0, 9e9) if sg[j] > 0 else (-9e9, 0.0))):
            l2, h2 = ((Lw - a) / b, (Hw - a) / b) if b > 0 else ((Hw - a) / b, (Lw - a) / b)
            lo, hi = max(lo, l2), min(hi, h2)
        a, b = 2 * math.cos(al) * U(x) - a, -b
    return lo, hi


def run():
    t0 = time.time(); out = dict(MS=MS, NG=NG, NS=NS, CAP=CAP)
    # (K2) and (C2)–(C4)
    rng = random.Random(1136); K2 = collections.Counter()
    for _ in range(30000):
        m = rng.choice([6, 18, 30, 52]); e = rng.uniform(0, 2); al = math.pi / (2 * m + e)
        u1, u2 = rng.uniform(-1, 1), rng.uniform(-1, 1); gate = rng.choice('ab')
        sa = math.sin(al); top = math.sin(((u1 if gate == 'a' else u2) + 1) * al) / sa
        p = rng.uniform(0, top)
        T = window_map(u1, u2, al, gate, p); S = stair(u1, u2, al, gate, (p, 1))
        if T[0] == 'top' or S[0] == 'top': K2['top'] += 1; continue
        a_, b_ = (u1, u2) if (u2 - u1) % 2 > 1 else (u2, u1); sub = 'I' if b_ > a_ else 'II'
        same = lambda R: R[0] != 'top' and R[0] == T[0] and abs(R[1][0] - T[1]) < TOL
        K2[(sub, 'ok' if same(S) else 'BAD')] += 1
        for ctl, applies in (('loop', sub == 'II'), ('strip', sub == 'I'), ('orient', (u2 - u1) % 2 < 1)):
            if applies:
                R = stair(u1, u2, al, gate, (p, 1), ctl=ctl); K2[(ctl, 'n')] += 1; K2[(ctl, 'fired')] += not same(R)
    out['K2'] = {f'{k[0]}:{k[1]}' if isinstance(k, tuple) else k: v for k, v in K2.items()}
    print(f'K2 done {time.time() - t0:.0f}s', flush=True)
    # (K1), (K3), (K4), (C1)
    C = collections.Counter(); cells = {}
    for m in MS:
        for k in range(NG):
            G = 0.02 + 0.96 * (k + PHI) / NG; e = 2 * G
            for i in range(NS):
                s = (i + 0.5) / NS; B = billiard(s, G, m)
                if B is None: C['capped'] += 1; continue
                lab, sg = B; climb = max(abs(q) for q, _ in lab) > 1; kind = 'climb' if climb else 'stay'
                if climb:
                    n, bad = gate_check(lab, e); C['K1 visits'] += n; C['K1 bad'] += bad
                bw = bill_walk(lab); seq, how = chain(s, G, m)
                ok = how == 'close' and seq == bw; C[f'K3 {kind}'] += 1; C[f'K3 {kind} bad'] += not ok
                if climb:
                    seq1, how1 = chain(s, G, m, ctl='phase'); C['C1 n'] += 1; C['C1 fired'] += not (how1 == 'close' and seq1 == bw)
                    key = (m, k, tuple(map(tuple, lab)))
                    if key not in cells:
                        bc = bill_cell(s, G, m, lab, sg); cc = chain_cell(s, G, m)
                        cells[key] = (bc, cc)
        print(f'm = {m}: {time.time() - t0:.0f}s', flush=True)
    k4 = [abs(bc[0] - cc[0]) < TOL and abs(bc[1] - cc[1]) < TOL if cc else False for bc, cc in cells.values()]
    C['K4 cells'] = len(k4); C['K4 bad'] = len(k4) - sum(k4)
    C['K4 width min'] = min(bc[1] - bc[0] for bc, _ in cells.values())
    out['main'] = dict(C); out['secs'] = time.time() - t0
    json.dump(out, open(OUT, 'w'), indent=1); report(out)


def report(out=None):
    out = out or json.load(open(OUT)); K2 = out['K2']; C = out['main']
    print(f"(K1) gate lemma: {C['K1 visits'] - C['K1 bad']}/{C['K1 visits']} visits")
    for sub in ('I', 'II'): print(f"(K2) case {sub}: {K2.get(sub + ':ok', 0)}/{K2.get(sub + ':ok', 0) + K2.get(sub + ':BAD', 0)}")
    print(f"     inadmissible (skipped) {K2.get('top', 0)}")
    for kind in ('stay', 'climb'): print(f"(K3) walk = billiard, {kind}: {C[f'K3 {kind}'] - C[f'K3 {kind} bad']}/{C[f'K3 {kind}']}")
    print(f"(K4) chain cylinder = billiard cell: {C['K4 cells'] - C['K4 bad']}/{C['K4 cells']} distinct climber cells (min width {C['K4 width min']:.2e})")
    print(f"(C1) phases dropped ≠: {C['C1 fired']}/{C['C1 n']} (>= 50 %)")
    for ctl, thr in (('loop', 0.01), ('strip', 0.01), ('orient', 0.2)):
        n = K2.get(ctl + ':n', 0); fz = K2.get(ctl + ':fired', 0); print(f"(C) {ctl}: {fz}/{n} = {fz / max(n, 1):.3f} (>= {thr})")
    print(f"capped launches {C.get('capped', 0)};  secs {out['secs']:.0f}")


if __name__ == '__main__':
    {'report': report}.get(sys.argv[1] if sys.argv[1:] else 'run', run)()
