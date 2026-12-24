"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1128_tree_subst.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1128 — queue `s1127-c` ⊕ `s1127-d`: [TG-FAREY]'s tree maps S, R, T act on staying WORDS of the G > ½ zone Z by explicit
TOKEN SUBSTITUTIONS, which is why they act on pairs by the affine maps of [TREE-RHO] (proof: general_triangles.md §s1128).

OBJECT. T_G (tg_word convention, e = 2G, letters (k₁, k₂), p′ = −p + 2(k₁e + k₂)); Z = {s > 2G − 1}, X = 1/(2(1 − G)),
v = (s − 2G + 1)/(2(1 − G)); S, R, C, T = C∘S on (X, v) exactly as §s1022 (5)–(6). TOKENS: a staying word of Z is
(1, 2h₁)(0, 2h₁ + 2ε₁)(1, 2h₂)… with h_{j+1} − h_j = m_j; the pair j is the token U (ε, m) = (1, 1), Z (1, 0), D (0, −1); the
word closes at the first D with h = 0 (its pair is (1, 0)(0, 0), the FOLD F).
(K1) TOKEN MODEL ([TOK-ROT]): the token word of the launch (X, v) is the itinerary of t ↦ t − 1 on ℝ/Xℤ from t₀ = X − v/2,
     symbols D on (0, ½], U on (½, 1], Z on (1, X], height h = #U − #D so far, stopped at the first D with h = 0.
(K2) SUBSTITUTIONS: tok(S·) = Z·σ_S(tok), σ_S: U ↦ UZ, D ↦ DZ, Z ↦ Z, F ↦ F;
                    tok(R·) = σ_R(tok),   σ_R: Z ↦ UZD, U, D, F fixed;
                    tok(T·) = Z·σ_T(tok), σ_T: U ↦ UZ, D ↦ ZD, Z ↦ UZD, F ↦ ZF.
(K3) PAIRS: with N_Y := Σ_{tokens Y} z^h (F counted in N_D), P = (z, −1)(N_Z + N_U) + (1, −1)N_D and N_D = zN_U + 1, so (K2) gives
     ρ(S), ρ(R), ρ(T) of [TREE-RHO] (sympy, exact — scratch data/scratch/s1128/rho_sym.py); here re-checked numerically on words.
(K4) z = 1 ([AK-TIME]): in token coordinates n = (N_Z, N_U) the maps are S: (1 + N_Z + (1 + z)N_U, N_U), R: (zN_Z, N_U + N_Z),
     T: (2 + zN_Z + 2zN_U, N_U + N_Z); at z = 1, (τ, p) := (2#U + 2, #Z) is §s1022 (7)'s AK displacement — checked against the AK
     walk itself (θ = X − 1 unreduced, u₀ = 1 − v/2, τ = first return of S to 0, p = ⌈u₀ + τθ⌉ − 1).
PRE-REGISTERED (s1128). Found in scratch (data/scratch/s1128/tok.py, ~20 hand-read words; derivation by hand). Fresh seed 11281,
  EXACT RATIONALS (Fraction; ties are a null set). Predictions: (K1) 100 % of ≥ 2 000 decided launches, X ∈ (1, 9); (K2) 100 % of
  ≥ 1 500 launches for each of S, R, T; (K3) 100 % at two z; (K4) 100 % of ≥ 1 000.
  Controls (must FIRE): (c1) the model with D ↔ U intervals swapped misses ≥ 95 %; (c2) σ_R ↔ σ_T swapped (dropping T's outer Z's)
  misses ≥ 95 %; (c3) ρ(S) with (1 + z) → 2 (its z = 1 value) misses ≥ 95 % of the S pair checks on words with a U (q·N_U = 0 otherwise) at generic z.
  Could it come out otherwise? Yes — the model is derived by hand through rounding identities (a sign or interval slip shows at
  once), and the substitutions by inducing the rotation on a sub-arc whose ends I chose; T's derivation uses θ ∈ (½, 1), R's θ < ½.
PRIOR ART: [TREE-RHO] (the maps, measured), [TG-ORBIT]/[TG-FAREY] (the tree, via §s664 (4) AK walk and (P), (R2), (D) on AK
  cells), [AK-TIME] (§s665c, the (τ, p) rules), [J-AFFINE] (the word-level (W) pattern). §s664 (4) proves the z-walk ↔ AK walk
  with EVENTS, not letters — no letter-level dictionary in the ledgers (grep "token", "itinerary", "(1, 2h)" → nothing on Z words).
  rulings.py --grep substitution → other objects (NB-080, WFLOOR-…); "tree rho" → none. DATA: data_index --grep token → none.
OUTCOME (s1128, run 1 ⊕ run 2 = run 1 + labelled POST HOC lines, seed 11281) — FAIL on TWO pre-registered items; every claim met.
  MET: (K1) 2 000/2 000 launches letter for letter (9 undecided at the cap); (K2) S 1 997/1 997, R 1 992/1 992, T 1 992/1 992;
    (K3) 600/600 per letter at z₁ AND z₂ (token pair, token-algebra ρ AND the [TREE-RHO] matrices verbatim); controls (c1)
    2 000/2 000, (c3) 294/294.
  NOT MET: (K4) 613/2 000 — τ = 2#U + 2 matched 2 000/2 000, but my AK-side p (⌈u₀ + τθ⌉ − 1, the displacement of u_τ) was a
    convention guess: it exceeds #Z by ⌊X⌋ − 1 or ⌊X⌋. POST HOC: p := ⌈u₀ + (τ − 1)θ⌉ − 1 — the displacement of the LAST point
    u_{τ−1}, the fold visit — equals #Z 2 000/2 000 (derivation: #Z = Σ k_i = (τ − 1)θ + ω₀ − ω_{τ−1}), and §s1022 (7)'s
    recursion along the address gives (τ, p) = (2#U + 2, #Z) 1 997/1 997 (3 without an address, near cuts). (c2) 2 995/3 984
    = 75 % < 95 %: σ_T without its outer Z's agrees with σ_R on U-free, D-free words (σ_T(Zᵏ) = (UZD)ᵏ) — the control could not
    fire there; a design flaw of the control, not a miss of the claim.
  → general_triangles.md §s1128.
Usage: probes/s1128_tree_subst.py → data/s1128_tree_subst.json
"""
import json, math, random, cmath
from s1127_tree_rho import address
from fractions import Fraction as Fr
from collections import Counter

OUT = 'data/s1128_tree_subst.json'
Z1, Z2 = cmath.exp(2j * 0.0731), cmath.exp(2j * 0.1913)
CAP = 6000


def tg_word(s, e, cap=CAP):
    p, k1, k2, out = s, 0, 0, []
    for _ in range(cap):
        sg = 1 if p > 0 else -1; k1n = -k1 + sg; F = -p + k1n * e - k2; d = round(F / (2 * sg)); k2n = -k2 - 2 * sg * d
        p = -p + 2 * (k1n * e + k2n); k1, k2 = k1n, k2n; out.append((k1, k2))
        if k1 == 0 and k2 == 0: return out
    return None


def tokens_of(w):
    if w is None or len(w) % 2 or any(w[i][0] != 1 - i % 2 for i in range(len(w))): return None
    a = [w[i][1] // 2 for i in range(0, len(w), 2)]; b = [w[i][1] // 2 for i in range(1, len(w), 2)]
    out = ''
    for j in range(len(a) - 1):
        t = {(1, 1): 'U', (1, 0): 'Z', (0, -1): 'D'}.get((b[j] - a[j], a[j + 1] - a[j]))
        if t is None: return None
        out += t
    return out if (a[-1], b[-1]) == (0, 0) else None


def model(X, v, swap=False, cap=CAP // 2):
    t = X - v / 2; h = 0; out = ''
    for _ in range(cap):
        if t > 1: c = 'Z'
        elif (t > Fr(1, 2)) != swap: c = 'U'
        else: c = 'D'
        if c == 'D' and h == 0: return out
        out += c; h += {'U': 1, 'D': -1, 'Z': 0}[c]
        t -= 1
        if t <= 0: t += X
    return None


def toGs(X, v): G = 1 - 1 / (2 * X); return G, 2 * G - 1 + 2 * (1 - G) * v
def mS(X, v): return X + 1, v
def mR(X, v): t = X - 1; th = t / (1 + 2 * t); return 1 + th, 2 * th + (1 - 2 * th) * v
def mT(X, v): X = X + 1; ts = X - 1; th = ts / (2 * ts - 1); return 1 + th, (2 * th - 1) * (1 - v)
SUB = {'S': ({'U': 'UZ', 'D': 'DZ', 'Z': 'Z'}, 'Z', ''), 'R': ({'U': 'U', 'D': 'D', 'Z': 'UZD'}, '', ''),
       'T': ({'U': 'UZ', 'D': 'ZD', 'Z': 'UZD'}, 'Z', 'Z')}


def subst(tok, L, swapRT=False):
    if swapRT: L = {'R': 'T', 'T': 'R', 'S': 'S'}[L]
    d, pre, suf = SUB[L]
    if swapRT: pre = suf = ''
    return pre + ''.join(d[c] for c in tok) + suf


def word_of(X, v):
    G, s = toGs(X, v); return tg_word(s, 2 * G)


def pair_tokens(tok, z):
    h = 0; P = [0j, 0j]
    for c in tok + 'D':
        if c in 'UZ': P[0] += z ** (h + 1); P[1] -= z ** h
        else: P[0] += z ** h; P[1] -= z ** h
        h += {'U': 1, 'D': -1, 'Z': 0}[c]
    return P


def pair_word(w, z):
    P = [0j, 0j]
    for nu, (k1, k2) in enumerate(w, 1): P[k1] += (-1) ** nu * z ** (k2 // 2)
    return P


def rho(L, P, z, c3=False):
    P0, P1 = P; d = z - 1
    if L == 'S':
        q = 2 if c3 else 1 + z
        # rho(S) written through token coords so that c3 can replace (1 + z) by 2
        NU = (P0 - 1 + z * (P1 + 1)) / (z * (1 - z)); NZ = -(P1 + 1) - (1 + z) * NU
        nz, nu = 1 + NZ + q * NU, NU
    elif L == 'R':
        NU = (P0 - 1 + z * (P1 + 1)) / (z * (1 - z)); NZ = -(P1 + 1) - (1 + z) * NU; nz, nu = z * NZ, NU + NZ
    else:
        NU = (P0 - 1 + z * (P1 + 1)) / (z * (1 - z)); NZ = -(P1 + 1) - (1 + z) * NU; nz, nu = 2 + z * NZ + 2 * z * NU, NU + NZ
    nd = z * nu + 1
    return [z * (nz + nu) + nd, -(nz + nu) - nd]


def rho_matrix(L, P, z):   # the [TREE-RHO] matrices verbatim (independent of the token algebra above)
    P0, P1 = P; d = z - 1
    if L == 'S': return [(-2 * P0 - z * (z + 1) * P1) / d - 1, ((z + 1) / z * P0 + 2 * z * P1) / d + 1 / z]
    if L == 'R': return [(z * (z + 3) * P0 + 2 * z * (z + 1) * P1) / d + z + 1, (-2 * (z + 1) * P0 - (3 * z + 1) * P1) / d - 2]
    return [(z * (z + 1) * P0 + 2 * z * P1) / d + z + 1, (-2 * z * P0 - (z + 1) * P1) / d - 2]


def close(a, b): return max(abs(x - y) for x, y in zip(a, b)) < 1e-7 * max(1.0, max(abs(y) for y in b))


def ak(X, v, cap=20000):
    th = X - 1; u0 = 1 - v / 2; S = 0
    for k in range(cap):
        u = u0 + k * th; fr = u - math.ceil(u) + 1          # in (0, 1]
        S += 1 if fr > Fr(1, 2) else -1
        if S == 0: tau = k + 1; return tau, math.ceil(u0 + tau * th) - 1
    return None


def rnd(rng, lo, hi, den=10 ** 9): return lo + Fr(rng.randrange(1, den), den) * (hi - lo)


def main(seed=11281):
    rng = random.Random(seed); st = Counter()
    while st['K1_n'] < 2000 and st['draws'] < 20000:
        st['draws'] += 1
        X = 1 + rnd(rng, 0, 8) * rnd(rng, 0, 1); v = rnd(rng, 0, 1)
        tok = tokens_of(word_of(X, v))
        if tok is None: st['undecided'] += 1; continue
        st['K1_n'] += 1; st['K1_ok'] += model(X, v) == tok; st['c1_miss'] += model(X, v, swap=True) != tok
        # (K4)
        a = ak(X, v)
        if a is not None:
            st['K4_n'] += 1; st['K4_ok'] += a == (2 * tok.count('U') + 2, tok.count('Z'))
            # POST HOC (after run 1): p measured at the LAST point u_{τ−1} (the fold visit), and §s1022 (7)'s recursion on the address
            st['K4ph_last_n'] += 1; st['K4ph_last_ok'] += a[0] == 2 * tok.count('U') + 2 and math.ceil(1 - v / 2 + (a[0] - 1) * (X - 1)) - 1 == tok.count('Z')
        W = address(float(X), float(v))
        if W is not None:
            tp = (2, 1)
            for c in reversed(W):
                t_, p_ = tp; tp = {'S': (t_, p_ + t_ - 1), 'R': (t_ + 2 * p_, p_), 'T': (t_ + 2 * p_, t_ + p_)}[c]
            st['K4ph_rec_n'] += 1; st['K4ph_rec_ok'] += tp == (2 * tok.count('U') + 2, tok.count('Z'))
        # (K2), (K3)
        for L, f in (('S', mS), ('R', mR), ('T', mT)):
            X2, v2 = f(X, v); tok2 = tokens_of(word_of(X2, v2))
            if tok2 is None: st[f'K2{L}_undecided'] += 1; continue
            st[f'K2{L}_n'] += 1; st[f'K2{L}_ok'] += subst(tok, L) == tok2
            if L != 'S': st['c2_n'] += 1; st['c2_miss'] += subst(tok, L, swapRT=True) != tok2
            if st[f'K3{L}_n'] < 600:
                st[f'K3{L}_n'] += 1
                ok = True
                for z in (Z1, Z2):
                    P = pair_word(word_of(X, v), z); P2 = pair_word(word_of(X2, v2), z)
                    ok &= close(pair_tokens(tok, z), P) and close(rho(L, P, z), P2) and close(rho_matrix(L, P, z), P2)
                st[f'K3{L}_ok'] += ok
                if L == 'S' and 'U' in tok:
                    st['c3_n'] += 1; st['c3_miss'] += not close(rho('S', pair_word(word_of(X, v), Z1), Z1, c3=True), pair_word(word_of(X2, v2), Z1))
    for k in sorted(st): print('  ', k, st[k])
    checks = dict(K1=st['K1_ok'] == st['K1_n'] >= 2000,
                  K2=all(st[f'K2{L}_ok'] == st[f'K2{L}_n'] >= 1500 for L in 'SRT'),
                  K3=all(st[f'K3{L}_ok'] == st[f'K3{L}_n'] > 0 for L in 'SRT'),
                  K4=st['K4_ok'] == st['K4_n'] >= 1000,
                  c1=st['c1_miss'] >= 0.95 * st['K1_n'], c2=st['c2_miss'] >= 0.95 * st['c2_n'], c3=st['c3_miss'] >= 0.95 * st['c3_n'])
    print(checks); ok = all(checks.values())
    print('  POST HOC: K4 last-point', st['K4ph_last_ok'], '/', st['K4ph_last_n'], '; K4 recursion', st['K4ph_rec_ok'], '/', st['K4ph_rec_n'])
    json.dump(dict(stats=dict(st), checks=checks, verdict='ALL_OK' if ok else 'FAIL'), open(OUT, 'w'), indent=1)
    print('ALL_OK' if ok else 'FAIL')


if __name__ == '__main__':
    main()
