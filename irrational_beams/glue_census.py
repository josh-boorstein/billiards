"""[Deposit] Remark 2.4 (the corners J <= 7: V_J closed form and the identity with Theorem A(F)) and Example 3.9 (Theorem A(ST): the identity
symbolically for every j, m, and at random (alpha, m), j <= 8); also the research census (A), (C), (D) of the finite points q <=
128 (not printed in the paper; reported, not checked). Input data/finite_atlas_Q128.json (=
tg_limit_map/data/finite_atlas_Q128.json, rows equal to the research record data/s1021_finite_atlas_Q128.json). Paper: "Irrational
right triangles with finitely many perpendicular beams: the angle equations of a continued-fraction class are matrix products"
(the gluing note, in preparation). Research name: probes/s1110_glue_census.py, copied verbatim except imports (deposit names),
paths (data/ and figs/ under irrational_beams/) and this paragraph. Run through run_glue.py.

s1110 — queue `s1109-a` (overnight): is the gluing equation a matrix word at EVERY non-degenerate finite point of T_G?
POST HOC keeper of data/scratch/s1110/{classify,census,look*,rows,rowlaw,room0*,b2fam,fitlaw*,krow*,corner}.py.

OBJECT. For a finite point G, cells j = 0..N-1 bottom -> top (exact leg partition, s1021_finite_atlas.cells_at), cell j's word
(k1_nu, k2_nu), nu = 1..ell (closing hit k1 = k2 = 0). Its PAIR is the Laurent polynomial P_j(w, z) = sum_nu (-1)^nu w^k1 z^(k2/2),
and V(w, z) := sum_j (-1)^(N-1-j) P_j. With w = e^{i eps}, z = e^{2i alpha}: cell j's reversal centre is c_j = -2cot(alpha) Im P_j
(beamcorr lem:reversal, k0 even), and the tiling form of the gluing equation (§s1106b (2), ↓s1109 off the class) is
-2cot(alpha) Im V(e^{i eps}, e^{2i alpha}) = 1. At K = -1 class points (V0, V1) := the w^0, w^1 coefficients = [GLUE-PRODUCT]'s pair.

WHAT IS CHECKED (all exact):
 (A) census of every finite point q <= 128 (154, [TG-CENSUS-EXACT]) by scale K ((K+1)(K+2) < xi <= (K+2)(K+3), xi = 1/(2G)) and
     strip: top unit (xi > (K+2)(K+3) - 1; class or not), corner (xi = (K+2)(K+3)), door (xi <= (K+1)(K+3)); in-range and
     non-degenerate flags from data/s1021_finite_atlas_Q128.json. Every K = -1 class point: levels {0, 1} only and (V0, V1) =
     s1106's product formula at z = 3/2, -5/7.
 (B) CORNERS G = 1/(2J(J+1)), J = 1..7: V_J = [J odd] + sum_{even 2<=l<=J} w^-l - sum_{odd l<=J} w^l (z-free: all cells are ladders),
     so -2cot(alpha) Im V_J - 1 = 2cot(alpha) sum_{l=1}^J sin(l eps) - 1, and at eps = pi - 2m alpha
     (-1)^J cos(alpha) sin((2J+1)m alpha) - sin((m-1)alpha) = -sin(alpha) sin(eps/2) (2cot(alpha) sum sin(l eps) - 1):
     Theorem A's (F) (beamcorr eq:F) IS the corner's tiling-form gluing equation, identically. Checked at random (alpha, m).
 (B') Theorem A's (ST) row j (the class point [0; j-1, 1], V = f^j(0)): 2cos(a) sin(ja) sin((2m-j+1)a) + sin^2 a - 2sin^2(ja)
     = (-1)^(j+1) sin^2(a) T, T := -2cot(a) Im[V0 + w V1] - 1, w = -z^-m — exactly: random (a, m), j <= 8, AND symbolically
     for every j, m (st_symbolic: e^{ia}, e^{ija}, e^{ima} independent; residual 0 at both parities of j).
 (C) K = 0 DOOR ROWS (§s995 rows tau_r + 4j, tau = xi/(3(xi - 2))): for every K = 0 door point, tau + 4j, j = 0..5: finiteness and
     the ROW LAW V(tau + 4) = z^-1 V(tau) + b (every level; b constant along the row) from the first settled j. The [ROOM1-LIFT]
     rows (§s991) in closed form, i = 0..8:
       tau = 2 + 4i:   V = w^-2 (2 z^-i + 4 sum_{n<i} z^-n) - w (z^-(i+1) + 4 sum_{1<=n<=i} z^-n + 1)
       tau = 9/2 + 4i: V = w^-2 (4 z^-(i+1) + 8 sum_{1<=n<=i} z^-n + 5) - w (2 z^-(i+2) + 8 sum_{2<=n<=i+1} z^-n + 6 z^-1 + 1).
     The same closed forms from §s991 Steps 1-4's PROVED residue formulas alone (H = -(r_nu + r_{nu-1})/4 - k1 e*/2, histograms
     of even/odd hits = V_{-2}, 1 - V_1), i <= 200, no orbit — row A's hand proof: general_triangles.md §s1110 (4).
     CONTROLS (must fire): the law with z^0 or z^-2 in place of z^-1 fails on every row with >= 2 settled steps; pairing a row's
     member with the next member of a DIFFERENT row gives a non-constant b.
 (D) K = -1 OVER-STEP points (out of range; every non-class finite point in (1/4, 1/2), [CONJC-QUARTER]): theta = [0; c, 1, 2] is
     finite for c in {2, 3, 7, 8} only among c <= 10 (Ralston's step c -> c - 1 does not carry finiteness off the class), and the
     room-0 block equals f^{c+1}(0) - (-1)^c e_0 exactly when the tail has ONE climbing cell of shape A X A (A = the terminal cell's
     walk, X one room-(2, 3) excursion) — counted over the tails [1,2], [1,6], [1,1,4], [1,3,2], [1,1,2], [1,5,2], [1,2,2], [1,10].
PRIOR ART: §s1106b–§s1107b ([GLUE-PRODUCT], [GLUE-PRODUCT-K]); §s1109 tiling census; §s991 [ROOM1-LIFT] (the two rows' cells);
 §s995 [ROW-SETTLE] (rows tau_r + 4j); §s990 (3) (room-1 step = three room-0 steps); [CONJC-QUARTER], [CLIMB-OVERSTEP];
 Theorem A (F) (beamcorr eq:F); rulings.py --grep gluing / "row law" / corner / door -> nothing on V off the class.
DATA: data/s1021_finite_atlas_Q128.json (the 154 points and flags); data_index.py --grep "finite point" -> none.
Usage: probes/s1110_glue_census.py   (~4 min) -> data/s1110_glue_census.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json, os, sys, random, time
from fractions import Fraction as Fr
from collections import defaultdict
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import mpmath as mp
from finite_atlas import cells_at
from tower_lift import in_class
from selfsim_towers import cf
import glue_product as GP

OUT = 'data/glue_census.json'


def V_of(G, capmul=20):
    cells, st = cells_at(G, cap=max(400, capmul * G.denominator), maxpieces=200000)
    if st != 'finite':
        return None, st, None
    N = len(cells); V = defaultdict(int)
    for j, c in enumerate(cells):
        for nu, (k1, k2) in enumerate(c['word'], 1):
            V[(k1, k2 // 2)] += (-1) ** (N - 1 - j) * (-1) ** nu
    return {k: v for k, v in V.items() if v}, cells, N


def comp(V, k): return {e: c for (kk, e), c in V.items() if kk == k}
def shift(p, s): return {e + s: c for e, c in p.items()}
def sub(p, q):
    r = defaultdict(int)
    for e, c in p.items(): r[e] += c
    for e, c in q.items(): r[e] -= c
    return {e: c for e, c in r.items() if c}
def ev(p, z): return sum(Fr(c) * z ** e for e, c in p.items())


def scale_strip(G):
    xi = 1 / (2 * G); K = -1
    while not ((K + 1) * (K + 2) < xi <= (K + 2) * (K + 3)): K += 1
    if xi == (K + 2) * (K + 3): return K, 'corner', None
    if xi <= (K + 1) * (K + 3): return K, 'door', None
    if xi < (K + 2) ** 2: return K, 'top', None
    c = (K + 2) * (K + 3) - 1
    if xi > c:
        th0 = xi - c; return K, 'topunit', in_class(2 * th0 / (1 + th0))
    return K, 'mid', None


def law_from(seq, s=-1):
    """first index from which V(j+1) = z^s V(j) + b with b constant on every level (needs >= 2 steps), else None"""
    for a in range(len(seq) - 2):
        t = seq[a:]; levs = sorted(set(k for V in t for k, _ in V)); ok = True
        for lv in levs:
            bs = [sub(comp(t[i + 1], lv), shift(comp(t[i], lv), s)) for i in range(len(t) - 1)]
            if not all(b == bs[0] for b in bs): ok = False; break
        if ok: return a
    return None


def G_tau(t): x = 6 * t / (3 * t - 1); return 1 / (2 * x)


def corner_closed(J):
    V = {(0, 0): 1} if J % 2 else {}
    for l in range(1, J + 1):
        V[(l, 0) if l % 2 else (-l, 0)] = -1 if l % 2 else 1
    return V


def room1_closed(fam, i):
    V = defaultdict(int)
    if fam == 'A':
        V[(-2, -i)] += 2
        for n in range(i): V[(-2, -n)] += 4
        V[(1, -(i + 1))] -= 1; V[(1, 0)] -= 1
        for n in range(1, i + 1): V[(1, -n)] -= 4
    else:
        V[(-2, -(i + 1))] += 4; V[(-2, 0)] += 5
        for n in range(1, i + 1): V[(-2, -n)] += 8
        V[(1, -(i + 2))] -= 2; V[(1, -1)] -= 6; V[(1, 0)] -= 1
        for n in range(2, i + 2): V[(1, -n)] -= 8
    return {k: v for k, v in V.items() if v}


def room1_from_formulas(imax):
    """Heights H_nu = -(r_nu + r_{nu-1})/4 - k1_nu e*/2 from §s991 Steps 1-4's closed forms (no orbit; units 1/D, D = 6 tau):
    their even/odd-hit histograms must be room1_closed's V_{-2} and 1 - V_1. Returns 'mismatches/total'."""
    bad = tot = 0
    for fam in 'AB':
        for i in range(imax + 1):
            tau = Fr(4 * i + 2) if fam == 'A' else Fr(9, 2) + 4 * i; D = 6 * tau
            npairs = 4 * i + 2 if fam == 'A' else 8 * i + 9
            def xi(l):
                y = 12 * l - 8
                if l % 2: return 2 * D - y
                return -y if (fam == 'A' or l <= 4 * i + 4) else 4 * D - y
            r = {1: Fr(0)}; om = D + 6
            for l in range(1, npairs + 1):
                r[2 * l] = r[2 * l - 1] + xi(l)
                r[2 * l + 1] = r[2 * l] + (om - 4 * D if xi(l) < -D + 6 else om) - xi(l)
            h = 2 * npairs + 2; e = D / 2 - 1
            H = {1: Fr(0)}
            for nu in range(2, h): H[nu] = -(r[nu] + r[nu - 1]) / (4 * D) - (1 if nu % 2 else -2) * e / (2 * D)
            ok = all(x.denominator == 1 for x in H.values()) and r[h - 1] == -D
            Vc = room1_closed(fam, i)
            ev = defaultdict(int); od = defaultdict(int)
            for nu in range(1, h): (od if nu % 2 else ev)[int(H[nu])] += 1
            ok = ok and dict(ev) == comp(Vc, -2) and {k: -v for k, v in od.items()} == sub(comp(Vc, 1), {0: 1})
            tot += 1; bad += not ok
    return f'{bad}/{tot}'


def st_symbolic():
    """(ST) identity for EVERY j and m, symbolically: x = e^{ia}, t = e^{ija}, M = e^{ima} independent; f^j(0) = S0 u + S1 e_z
    (B^i u = u + [i]_z e_z), S0 = sum_{i<j} (-1)^i, S1 = sum_{i<j} (-1)^i [i]_z; both parities of j. Returns the two residuals."""
    import sympy as sp
    x, t, M = sp.symbols('x t M'); out = []
    for s in (1, -1):
        z = x ** 2; S0 = sp.Rational(1, 2) * (1 - s); S1 = ((1 - s * t ** 2) / (1 + z) - S0) / (z - 1)
        V0 = S0 + 2 * z * S1; V1 = -S0 - (1 + z) * S1; P = V0 - V1 / M ** 2
        cj = lambda e: e.subs({x: 1 / x, t: 1 / t, M: 1 / M}, simultaneous=True)
        T = -2 * sp.I * (x + 1 / x) / (x - 1 / x) * (P - cj(P)) / (2 * sp.I) - 1
        sn = lambda e: (e - 1 / e) / (2 * sp.I); cs = lambda e: (e + 1 / e) / 2
        ST = 2 * cs(x) * sn(t) * sn(M ** 2 * x / t) + sn(x) ** 2 - 2 * sn(t) ** 2
        out.append(str(sp.simplify(sp.together(ST + s * sn(x) ** 2 * T))))
    return out


def main():
    t0 = time.time(); random.seed(1110); mp.mp.dps = 40
    rows = json.load(open('data/finite_atlas_Q128.json'))['rows']
    out = dict(points=[], checks={})
    # ---- (A) census ----
    nclass = okclass = 0
    for r in rows:
        G = Fr(r['G']); K, strip, cls = scale_strip(G)
        V, cells, N = V_of(G)
        assert V is not None
        rec = dict(G=r['G'], q=G.denominator, xi=str(1 / (2 * G)), K=K, strip=strip, cls=cls, inrange=r['inrange'],
                   nondeg=r['geom_nondeg'], N=N, levels=sorted(set(k for k, _ in V)),
                   V=[[k, e, c] for (k, e), c in sorted(V.items())],
                   cells=[dict(lo=str(c['lo']), hi=str(c['hi']), ell=c['ell']) for c in cells])
        if K == -1 and cls:
            nclass += 1
            d = cf(2 - 4 * G)
            if len(d) % 2: d = d[:-1] + [d[-1] - 1, 1]
            ok = set(rec['levels']) <= {0, 1} and all(
                GP.V(d, z) == [ev(comp(V, 0), z), ev(comp(V, 1), z)] for z in (Fr(3, 2), Fr(-5, 7)))
            okclass += ok
        out['points'].append(rec)
    from collections import Counter
    out['checks']['census'] = dict(n=len(rows), by_type={f'{a}|{b}|inrange={c}|nondeg={d}': n for (a, b, c, d), n in Counter(
        (p['strip'], p['cls'], p['inrange'], p['nondeg']) for p in out['points']).items()},
        class_Km1_product_formula=f'{okclass}/{nclass}')
    print('(A)', out['checks']['census'], flush=True)
    # ---- (B) corners ----
    byG = {p['G']: p for p in out['points']}; nB = 0; idmax = mp.mpf(0)
    for J in range(1, 8):
        p = byG[str(Fr(1, 2 * J * (J + 1)))]
        V = {(k, e): c for k, e, c in p['V']}; nB += (V == corner_closed(J))
        for _ in range(6):
            m = random.randint(2, 60); a = mp.pi / (2 * m + mp.mpf(random.uniform(0.01, 0.9)))
            eps = mp.pi - 2 * m * a
            T = 2 * mp.cot(a) * sum(mp.sin(l * eps) for l in range(1, J + 1)) - 1
            F = (-1) ** J * mp.cos(a) * mp.sin((2 * J + 1) * m * a) - mp.sin((m - 1) * a)
            idmax = max(idmax, abs(F + mp.sin(a) * mp.sin(eps / 2) * T))
    out['checks']['corners'] = dict(V_closed=f'{nB}/7', F_identity_max_residual=mp.nstr(idmax, 3))
    # (B') Theorem A (ST): ST_j = (-1)^(j+1) sin^2(alpha) T(f^j(0)) exactly
    stmax = mp.mpf(0)
    for j in range(1, 9):
        for _ in range(10):
            m = random.randint(max(2, 2 * j - 1), 80); a = mp.pi / (2 * m + mp.mpf(random.uniform(0.05, 0.95)))
            z = mp.e ** (2j * a); w = -z ** (-m)
            d = z - 1; B = [[-(1 + 3 * z) / d, -2 * z * (1 + z) / d], [2 * (1 + z) / d, z * (z + 3) / d]]; x = [0, 0]
            for _ in range(j): x = [1 - (B[0][0] * x[0] + B[0][1] * x[1]), -1 - (B[1][0] * x[0] + B[1][1] * x[1])]
            T = -2 * mp.cot(a) * mp.im(x[0] + w * x[1]) - 1
            ST = 2 * mp.cos(a) * mp.sin(j * a) * mp.sin((2 * m - j + 1) * a) + mp.sin(a) ** 2 - 2 * mp.sin(j * a) ** 2
            stmax = max(stmax, abs(ST - (-1) ** (j + 1) * mp.sin(a) ** 2 * T))
    out['checks']['corners']['ST_identity_max_residual'] = mp.nstr(stmax, 3)
    out['checks']['corners']['ST_identity_symbolic_all_j'] = st_symbolic()
    print('(B)', out['checks']['corners'], flush=True)
    # ---- (C) door rows ----
    drows = []; seqs = {}
    for p in out['points']:
        if not (p['strip'] == 'door' and p['K'] == 0): continue
        G = Fr(p['G']); xi = 1 / (2 * G); tau = xi / (3 * (xi - 2))
        seq = []; sts = ''
        for j in range(6):
            V, _, N = V_of(G_tau(tau + 4 * j), capmul=30); sts += 'f' if V is not None else 'c'; seq.append(V)
        rec = dict(G=p['G'], tau=str(tau), inrange=p['inrange'], nondeg=p['nondeg'], finite=sts)
        if sts == 'ffffff':
            rec['law_from'] = law_from(seq)
            rec['ctrl_z0_from'] = law_from(seq, 0); rec['ctrl_z2_from'] = law_from(seq, -2)
            seqs[str(tau)] = seq
        drows.append(rec)
    # cross-row control: member j of row r with member j+1 of row r' (r' != r): b must not be constant
    keys = sorted(seqs); nx = nxfire = 0
    for a, b in zip(keys, keys[1:] + keys[:1]):
        A, Bq = seqs[a], seqs[b]; mixed = [A[0], Bq[1], A[2], Bq[3], A[4], Bq[5]]
        nx += 1; nxfire += law_from(mixed) is None
    inr = [r for r in drows if r['inrange'] and r['finite'] == 'ffffff']
    out['checks']['door_rows'] = dict(
        rows=drows, inrange_all_finite=len(inr), inrange_law_holds=sum(r['law_from'] is not None for r in inr),
        law_from_hist=dict(Counter(str(r['law_from']) for r in inr)),
        control_z0_fires=sum(r['ctrl_z0_from'] is None for r in inr), control_z2_fires=sum(r['ctrl_z2_from'] is None for r in inr),
        control_crossrow_fires=f'{nxfire}/{nx}')
    print('(C)', {k: v for k, v in out['checks']['door_rows'].items() if k != 'rows'}, flush=True)
    nr = 0; nrt = 0
    for fam, t0_ in (('A', Fr(2)), ('B', Fr(9, 2))):
        for i in range(9):
            V, _, _ = V_of(G_tau(t0_ + 4 * i), capmul=30); nrt += 1; nr += (V == room1_closed(fam, i))
    out['checks']['room1_closed_forms'] = f'{nr}/{nrt}'
    out['checks']['room1_from_s991_formulas'] = room1_from_formulas(200)
    print('(C) [ROOM1-LIFT] closed forms', out['checks']['room1_closed_forms'], flush=True)
    # ---- (D) over-step K = -1 ----
    def G_th(dg):
        x = Fr(0)
        for d in reversed(dg): x = 1 / (d + x)
        return Fr(1, 2) - x / 4
    fam = {c: V_of(G_th([c, 1, 2]), capmul=40)[0] is not None for c in range(1, 11)}
    z = Fr(3, 7)
    def fpow(c, z):
        d = z - 1; B = [[-(1 + 3 * z) / d, -2 * z * (1 + z) / d], [2 * (1 + z) / d, z * (z + 3) / d]]
        x = [Fr(0), Fr(0)]
        for _ in range(c): x = [1 - (B[0][0] * x[0] + B[0][1] * x[1]), -1 - (B[1][0] * x[0] + B[1][1] * x[1])]
        return x
    tally = Counter()
    for tail in ([1, 2], [1, 6], [1, 1, 4], [1, 3, 2], [1, 1, 2], [1, 5, 2], [1, 2, 2], [1, 10]):
        for c in range(1, 11):
            V, cells, N = V_of(G_th([c] + tail), capmul=40)
            if V is None: continue
            climbers = [cl for cl in cells if any(abs(k1) >= 2 for k1, _ in cl['word'])]
            T = cells[0]['word']
            axa = len(climbers) == 1 and climbers[0]['word'][:len(T) - 1] == T[:-1] and \
                climbers[0]['word'][-len(T):] == T and all(abs(k1) >= 2 for k1, _ in climbers[0]['word'][len(T) - 1:-len(T)])
            pred = fpow(c + 1, z); pred[0] -= (-1) ** c
            hit = [ev(comp(V, 0), z), ev(comp(V, 1), z)] == pred
            tally[(axa, hit)] += 1
    out['checks']['overstep'] = dict(theta_c12_finite={c: f for c, f in fam.items()},
                                     axa_vs_room0_formula={f'AXA={a}|formula={h}': n for (a, h), n in tally.items()})
    print('(D)', out['checks']['overstep'], flush=True)
    out['secs'] = round(time.time() - t0, 1)
    json.dump(out, open(OUT, 'w'))
    print('wrote', OUT, out['secs'], 's')


if __name__ == '__main__':
    main()
