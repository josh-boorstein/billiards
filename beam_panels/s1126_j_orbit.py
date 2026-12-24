"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1126_j_orbit.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1126 — queue `s1125-d`, route (U): the DEFORMED STRIP MAP. [TG-WINDOW]'s reflection J (G' = 1 − G, s' = 2G − s) acts on staying
words as a label translation by e, hence on pairs as an AFFINE map J(v) = A v + u; with it, every staying cell of the (¼, ½) T_G atlas
has its pair in the orbit of u under ⟨B, Z, J⟩ ([J-AFFINE], [JBZ-ORBIT]).

OBJECT. T_G (tg_word convention, e = 2G, launch p₀ = s), staying cell = a closing word with every k₁ ∈ {0, 1}. Pair P(W) =
(Σ_{k₁=0} (−1)^ν z^{k₂/2}, Σ_{k₁=1} (−1)^ν z^{k₂/2}) (formal in z). B(z) = (z − 1)⁻¹[[−(1+3z), −2z(1+z)], [2(1+z), z(z+3)]],
Z = diag(1, z) (§s1106b chart), u = (1, −1), A = [[0, −z], [−1, 0]], J(v) := A v + u.
(W) WORD MAP — PROVED (hand, s1126; §s1126 (3)): for a staying cell C at G ∈ (¼, ½) whose J-partner (launch 2G − s at 1 − G) is a staying
    word W′, W(C) = (1, 0) · φ(W′) · (0, 0), φ(k₁, k₂) = (1 − k₁, k₂ + 2k₁) — i.e. labels x_{ν+1} = x′_ν + e and p_{ν+1} = p′_ν + e. Checked here.
(J) [J-AFFINE] — PROVED from (W): P(C) = A·P(W′) + u identically in z (the prefix (1, 0) gives −1 in P₁, φ(0, 0) = (1, 0) at the
    close and the trailing (0, 0) gives +1 in P₀; φ swaps the components and multiplies the k₁ = 1 part by z). Checked at two z.
(O) [JBZ-ORBIT] — MEASURED: every staying cell of the (¼, ½) atlas has P = ±γ(u), γ a word in B^{±1}, Z^{±1}, J^{±1}.
(F) consequence at finite α: a staying cell's exact panel-m cell has lo + hi = −2cot α Im[(1, w)·γ(u)] (z, w at its own panel) —
    [NCYL-787]'s centre identity ⊕ (O); checked end to end.
PRE-REGISTERED (s1126). Found in scratch (`data/scratch/s1126/jpartner.py`: affine fit exact 84/84, word map 84/84; `orbit_J.py`:
  98/105 at forward depth 9, 6 of the 7 rescued by a backward depth-5 meet-in-the-middle). OUT OF SAMPLE here, fresh seed 11262:
  60 strings σ = [0; c₁, c₂, …], c₁ ∈ [1, 4], c₂ ∈ [1, 12] (every residue mod 4), tails ∈ [1, 4]; the whole leg (s-grid 3000), every
  staying word with L ≤ 150. Predictions: (W) 100 % of cells with a staying partner; (J) 100 % at both z; (O) ≥ 99 % found (forward
  depth 9 ⊕ backward depth 6), misses listed with L; (F) 100 % of found cells admissible and non-empty at m ∈ {16, 96}.
  Every found γ is RE-VERIFIED at a second z (z₂) — a coincidence at one z is not an identity.
  Controls (must FIRE): (c1) the LINEAR map v ↦ A v (no + u) fails (J); (c2) (F) with γ's last letter dropped misses.
  Could it come out otherwise? Yes: the c₂ ≡ 2, 3 pairs missed ⟨B, Z⟩ entirely (14/24, §s1126 (2)); a second missing generator would
  leave a residue class unfound at any depth.
PRIOR ART: [TG-WINDOW] (J on cells, ℓ = ℓ′ + 2 — the word map (W) is its step-level form); [PANEL-GROUP] (renorm maps generate Γ₀(4),
  ⊕ the strip map Γ₀(2)); §s1120 [GLUE-ZFAREY] (ρ: L ↦ B, R⁴ ↦ Z on ⟨L, R⁴⟩); [RUNG-LEVELS], [CLIP-RUNG]; [NCYL-787] (centre identity).
  rulings.py --grep "panel group" / "deformed group" / "strip map" → nothing on a deformed strip map. DATA: data_index --grep pair → none.
OUTCOME (s1126). Run 1 FAILED on (W) only — an INSTRUMENT bug: the check omitted the trailing (0, 0) (the word map is
  (1, 0)·φ(W′)·(0, 0), as the scratch alignment had it); (J), which needs that suffix, passed 310/310. Fixed and re-run (run 2, same
  seed): (W) 155/155; (J) 310/310 (two z); (O) 213/215 = 99.1 % found, every c₂ residue (by c₂ mod 4: 59/59, 75/75, 36/38, 43/43),
  every γ re-verified at z₂ 213/213; misses L = 142, 134 (near the L ≤ 150 cap; depth-limited, unresolved); (F) 389/389 at
  m ∈ {16, 96} (37 empty, not scored). Controls FIRE: (c1) linear A misses 310/310; (c2) γ minus its outer letter misses 183/183.
  Predictions MET. → general_triangles.md §s1126 (3)–(4).
Usage: probes/s1126_j_orbit.py → data/s1126_j_orbit.json
"""
import json, random, cmath, math
from collections import Counter
import numpy as np
import mpmath as mp

from s1125_rung_levels import tg_word, to_word, cf_val

mp.mp.dps = 50
OUT = 'data/s1126_j_orbit.json'
Z1, Z2 = cmath.exp(2j * 0.0731), cmath.exp(2j * 0.1913)
PHI = lambda x: (1 - x[0], x[1] + 2 * x[0])
INV = {'B': 'b', 'b': 'B', 'Z': 'z', 'z': 'Z', 'J': 'j', 'j': 'J'}


def gens(z, lib=np):
    if lib is np:
        B = np.array([[-(1 + 3 * z), -2 * z * (1 + z)], [2 * (1 + z), z * (z + 3)]]) / (z - 1)
        Z = np.diag([1, z]); A = np.array([[0, -z], [-1, 0]]); u = np.array([1, -1], complex)
        Bi, Zi, Ai = np.linalg.inv(B), np.linalg.inv(Z), np.linalg.inv(A)
        return {'B': lambda v: B @ v, 'b': lambda v: Bi @ v, 'Z': lambda v: Z @ v, 'z': lambda v: Zi @ v,
                'J': lambda v: A @ v + u, 'j': lambda v: Ai @ (v - u)}, u
    d = z - 1
    B = mp.matrix([[-(1 + 3 * z) / d, -2 * z * (1 + z) / d], [2 * (1 + z) / d, z * (z + 3) / d]])
    Z = mp.matrix([[1, 0], [0, z]]); A = mp.matrix([[0, -z], [-1, 0]]); u = mp.matrix([1, -1])
    Bi, Zi, Ai = B ** -1, Z ** -1, A ** -1
    return {'B': lambda v: B * v, 'b': lambda v: Bi * v, 'Z': lambda v: Z * v, 'z': lambda v: Zi * v,
            'J': lambda v: A * v + u, 'j': lambda v: Ai * (v - u)}, u


def apply(word, z, lib=np):
    g, u = gens(z, lib)
    v = u
    for c in reversed(word):
        v = g[c](v)
    return v


def pair(ks, z):
    P = [0j, 0j]
    for nu, (k1, k2) in enumerate(ks, 1):
        P[k1] += (-1) ** nu * z ** (k2 / 2)
    return np.array(P)


def kf(v):
    return tuple(np.round([v[0].real, v[0].imag, v[1].real, v[1].imag], 7))


def build_table(depth=9):
    g, u = gens(Z1)
    table = {kf(u): ''}; front = [('', u)]
    for _ in range(depth):
        nf = []
        for w, v in front:
            for c, f in g.items():
                if w and INV[c] == w[0]: continue
                nv = f(v)
                if max(abs(nv)) > 1e5: continue
                k = kf(nv)
                if k not in table:
                    table[k] = c + w; nf.append((c + w, nv))
        front = nf
    return table


def find(P, table, back=6):
    g, _ = gens(Z1)
    for sgn in (1, -1):
        w = table.get(kf(sgn * P))
        if w is not None: return sgn, w
    for sgn in (1, -1):
        front = [('', sgn * P)]; seen = {kf(sgn * P)}
        for _ in range(back):
            nf = []
            for w, v in front:
                for c, f in g.items():
                    nv = f(v)
                    if max(abs(nv)) > 1e5: continue
                    k = kf(nv)
                    if k in seen: continue
                    seen.add(k)
                    hit = table.get(k)
                    if hit is not None: return sgn, w + INV[c] + hit   # P = (w ∘ c⁻¹ ∘ hit)(u): read left = outermost
                    nf.append((w + INV[c], nv))
            front = nf
    return None


def main(nstr=60, seed=11262):
    rng = random.Random(seed); table = build_table()
    print('forward table', len(table))
    st = Counter(); misses = []; ex = []
    for _ in range(nstr):
        digs = [rng.randint(1, 4), rng.randint(1, 12)] + [rng.randint(1, 4) for _ in range(14)]
        sig = cf_val(digs); G = 0.5 - sig / 4; e = 2 * G
        seen = set()
        for s in np.linspace(1e-5, 1 - 1e-5, 3000):
            ks = tg_word(s, e, 20000)
            if ks is None or tuple(ks) in seen: continue
            seen.add(tuple(ks))
            if any(k not in (0, 1) for k, _ in ks) or len(ks) > 150: continue
            r = digs[1] % 4
            # (W), (J)
            kp = tg_word(2 * G - s, 2 - e, 20000)
            if kp is not None and all(k in (0, 1) for k, _ in kp):
                st['W_n'] += 1; st['W_ok'] += [tuple(x) for x in ks] == [(1, 0)] + [PHI(x) for x in kp] + [(0, 0)]
                for z in (Z1, Z2):
                    A = np.array([[0, -z], [-1, 0]]); P, Pp = pair(ks, z), pair(kp, z)
                    st['J_n'] += 1; st['J_ok'] += np.abs(P - (A @ Pp + np.array([1, -1]))).max() < 1e-9
                    st['c1_miss'] += np.abs(P - A @ Pp).max() > 1e-9
            # (O)
            P = pair(ks, Z1); res = find(P, table)
            st[('O', r, 'found' if res else 'MISS')] += 1
            if res is None:
                misses.append((digs[:4], len(ks))); continue
            sgn, w = res
            ok2 = np.abs(pair(ks, Z2) - sgn * apply(w, Z2)).max() < 1e-7
            st['O_z2_ok'] += ok2; st['O_z2_n'] += 1
            if len(ex) < 12: ex.append((digs[:4], len(ks), sgn, w))
            # (F) finite panels
            W = to_word(ks)
            for m in (16, 96):
                Aa = mp.pi / (2 * m + mp.mpf(e)); a = float(Aa)
                if not (np.cos((W.k1 * e + W.k2) * a) > 0).all(): st['F_inadm'] += 1; continue
                lo, hi = W.interval(e, m)
                if hi - lo <= 0: st['F_empty'] += 1; continue
                z = mp.e ** (2j * Aa); wph = mp.e ** (1j * mp.mpf(e) * Aa); cot = mp.cot(Aa)
                v = apply(w, z, mp); C = float(-2 * cot * mp.im(sgn * (v[0] + wph * v[1])))
                st['F_n'] += 1; st['F_ok'] += abs(C - (lo + hi)) < 1e-8
                if len(w) > 1:
                    v2 = apply(w[1:], z, mp); C2 = float(-2 * cot * mp.im(sgn * (v2[0] + wph * v2[1])))
                    st['c2_n'] += 1; st['c2_miss'] += abs(C2 - (lo + hi)) > 1e-8
    for k in sorted(st, key=str): print('  ', k, st[k])
    print('misses (digs, L):', misses[:20])
    for x in ex: print('  ex', x)
    nO = sum(v for k, v in st.items() if isinstance(k, tuple)); fO = sum(v for k, v in st.items() if isinstance(k, tuple) and k[2] == 'found')
    ok = (st['W_ok'] == st['W_n'] > 0 and st['J_ok'] == st['J_n'] and fO >= 0.99 * nO and st['O_z2_ok'] == st['O_z2_n']
          and st['F_ok'] == st['F_n'] > 0 and st['c1_miss'] > 0 and st['c2_miss'] > 0)
    json.dump(dict(stats={str(k): v for k, v in st.items()}, misses=misses, examples=ex, verdict='ALL_OK' if ok else 'FAIL'),
              open(OUT, 'w'), indent=1, default=str)
    print('O found %d/%d' % (fO, nO)); print('ALL_OK' if ok else 'FAIL')


if __name__ == '__main__':
    main()
