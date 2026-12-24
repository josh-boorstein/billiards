"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1127_tree_rho.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1127 — queue `s1126-a` (canonical word) ⊕ `s1127-a`: [TG-FAREY]'s tree maps S, R, T = C∘S act on staying-word PAIRS by one
AFFINE map each, so every staying cell's pair is read off its TREE ADDRESS ([TREE-RHO]).

OBJECT. T_G (tg_word convention, e = 2G), pair P(W) = (Σ_{k₁=0} (−1)^ν z^{k₂/2}, Σ_{k₁=1} (−1)^ν z^{k₂/2}) (formal in z). G > ½ staying
zone Z = {s > 2G − 1}, coordinates X = 1/(2(1 − G)), v = (s − 2G + 1)/(2(1 − G)); S, R, C, T = C∘S and the base cell B exactly as
§s1022 (5)–(6) ([TG-ORBIT], [TG-FAREY]); a cell's ADDRESS = the word W with cell = W(B), by descent (S⁻¹ on X > 2; R⁻¹ on
{X < 3/2, v > 2(X − 1)}; T⁻¹ on {3/2 < X < 2, v < 2X − 3}).
  ρ(S) v = (z−1)⁻¹[[−2, −z(z+1)], [(z+1)/z, 2z]] v + (−1, 1/z)           (det 1, tr 2: parabolic; ρ(S)P(B) = P(B) + (z, −1))
  ρ(R) v = z·B(z)⁻¹ v + (z+1, −2)                                         (B(z) of §s1106b / §s1125 (7))
  ρ(T) v = (z−1)⁻¹[[z(z+1), 2z], [−2z, −(z+1)]] v + (z+1, −2)             (det −z)
  P(B) = (z+1, −2) — B(z)'s eigenvalue-1 eigenvector (§s1125 (7) line on B's spectrum).
(R1) CLAIM ([TREE-RHO] · MEASURED): every staying cell of Z with address W has P(W(B)) = ρ(W) P(B), ρ(W) = ρ(L₁)∘⋯∘ρ(L_k).
(R2) CONSEQUENCE with [J-AFFINE]: a (¼, ½) staying cell C whose [TG-WINDOW] partner (1 − G, 2G − s) lies in Z with address W has
     P(C) = J ρ(W) P(B), J(v) = Av + u — the CANONICAL word of `s1126-a`, read off the partner's tree address (an odd–odd Farey
     edge, [TG-FAREY]).
(R3) the climb inner words W̃ of [CLIMB-INSERT] with G̃ > ½ and launch in Z: P(W̃) = ρ(W) P(B) (resolves the G̃ > ¾ misses of
     §s1127 (4) — the (1,0)(0,2)-runs are S-powers).
(R4) at finite panels the centre identity with these pairs: lo + hi = −2cot α Im[(1, w) P] (mpmath dps 50).
PRE-REGISTERED (s1127). Found in scratch (`data/scratch/s1127/tree_rho.py`, `tree_rho_sym.py`: 37 distinct pairs per letter fit
  6 unknowns to 1e−13 at two z; sympy solution exact on 11/11 per letter). OUT OF SAMPLE here, fresh seed 11272. Predictions:
  (R1) 100 % of ≥ 300 distinct Z cells (X ∈ (1, 7)), at z₁ AND z₂; (R2) 100 % of (¼, ½) staying cells with a Z partner, and
  ≥ 99 % of (¼, ½) staying launches HAVE a Z partner ([TG-WINDOW]); (R3) 100 % of eligible inner words (C1 words, 10 G);
  (R4) 100 % of admissible non-empty cells at m ∈ {16, 96}.
  Controls (must FIRE): (c1) ρ(W) minus its outer letter misses ≥ 95 %; (c2) ρ(R) ↔ ρ(T) swapped misses ≥ 95 % of words containing
  R or T; (c3) translations dropped (linear parts only) misses ≥ 95 %.
  Could it come out otherwise? Yes — a tree map need not act on words at all (it changes e, and words are not e-local); the fit
  in scratch rests on 11–37 pairs per letter, shallow words.
PRIOR ART: [TG-ORBIT], [TG-FAREY] (the tree, in (e, s)); [J-AFFINE] (the strip-window map on pairs); [JBZ-ORBIT] (BFS words, no
  canonical form); §s1120 [GLUE-ZFAREY] (ρ: L ↦ B, R⁴ ↦ Z); [PANEL-GROUP]. rulings.py --grep deformed / tree map → LIT-064
  (Berggren tree, other object), nothing on deformed tree maps; grep of the closed forms "(z + 1, −2)" → §s1125's B-eigenvector
  line only. DATA: data_index --grep pair → none.
OUTCOME (s1127, run 1, seed 11272) — FAIL on ONE pre-registered item; every identity met.
  MET: (R1) 400/400 distinct Z cells at z₁ AND z₂ (addresses up to 193 letters; 7 draws on a cut, no address); (R2) identity
    97/97 distinct cells, both z; (R3) 2 327/2 327 inner words, 313/313 with G̃ > ¾; (R4) 172/172 (Z) ⊕ 86/86 ((¼, ½)) at
    m ∈ {16, 96}; controls FIRE — (c1) 399/399, (c2) 394/394, (c3) 399/399.
  NOT MET: (R2) coverage — only 7 041/14 753 (48 %) of (¼, ½) staying launches have their partner in Z (predicted ≥ 99 %: I
    misread [TG-WINDOW] as covering all of them). POST HOC (data/scratch/s1127/posthoc_R2.py, same seed, its own sample): every
    staying launch WITHOUT a Z partner (s > 4G − 1) is a RUNG, pair Bⁱ(u) — 7 810/7 810. So the (¼, ½) staying pairs are
    {Bⁱ(u)} ∪ {J ρ(W) P(B)}, the second read off the partner's tree address.
  → general_triangles.md §s1127 (6)–(7).
Usage: probes/s1127_tree_rho.py → data/s1127_tree_rho.json
"""
import json, math, random
from collections import Counter
import numpy as np
import mpmath as mp

from s1127_climb_insert import orbit, to_word, visits, map_visit, chain
import s1126_j_orbit as JO

mp.mp.dps = 50
OUT = 'data/s1127_tree_rho.json'


def toGs(X, v): G = 1 - 1 / (2 * X); return G, 2 * G - 1 + 2 * (1 - G) * v
def toXv(G, s): return 1 / (2 * (1 - G)), (s - 2 * G + 1) / (2 * (1 - G))


def inB(X, v): return (1 < X < 1.5 and v < 2 * (X - 1)) or (1.5 <= X < 2 and v > 2 * X - 3)


def address(X, v, cap=200):
    W = ''
    for _ in range(cap):
        if inB(X, v): return W
        if X > 2: W += 'S'; X -= 1
        elif X < 1.5 and v > 2 * (X - 1):
            t = X - 1; tp = t / (1 - 2 * t); W += 'R'; X, v = 1 + tp, (v - 2 * t) / (1 - 2 * t)
        elif 1.5 < X < 2 and v < 2 * X - 3:
            t = X - 1; ts = t / (2 * t - 1); W += 'T'; X, v = 1 + ts - 1, 1 - v / (2 * t - 1)   # C⁻¹ then S⁻¹
        else: return None
    return None


def mats(z, lib=np):
    if lib is np:
        d = z - 1
        return {'S': (np.array([[-2, -z * (z + 1)], [(z + 1) / z, 2 * z]]) / d, np.array([-1, 1 / z])),
                'R': (np.array([[z * (z + 3), 2 * z * (z + 1)], [-2 * (z + 1), -(3 * z + 1)]]) / d, np.array([z + 1, -2])),
                'T': (np.array([[z * (z + 1), 2 * z], [-2 * z, -(z + 1)]]) / d, np.array([z + 1, -2]))}
    d = z - 1
    return {'S': (mp.matrix([[-2 / d, -z * (z + 1) / d], [(z + 1) / (z * d), 2 * z / d]]), mp.matrix([-1, 1 / z])),
            'R': (mp.matrix([[z * (z + 3) / d, 2 * z * (z + 1) / d], [-2 * (z + 1) / d, -(3 * z + 1) / d]]), mp.matrix([z + 1, -2])),
            'T': (mp.matrix([[z * (z + 1) / d, 2 * z / d], [-2 * z / d, -(z + 1) / d]]), mp.matrix([z + 1, -2]))}


def rho(W, z, lib=np, swap=False, lin=False):
    m = mats(z, lib)
    if swap: m['R'], m['T'] = m['T'], m['R']
    v = np.array([z + 1, -2], complex) if lib is np else mp.matrix([z + 1, -2])
    for c in reversed(W):
        M, t = m[c]
        v = (M @ v if lib is np else M * v) + (0 * t if lin else t)
    return v


def J(v, z, lib=np):
    if lib is np: return np.array([[0, -z], [-1, 0]]) @ v + np.array([1, -1])
    return mp.matrix([[0, -z], [-1, 0]]) * v + mp.matrix([1, -1])


def close(a, b): return np.abs(a - b).max() < 1e-8 * max(1.0, np.abs(b).max())


def centre_check(ks, e, Pfun, st, tag):
    W = to_word(ks)
    for m in (16, 96):
        if not (np.cos((W.k1 * e + W.k2) * math.pi / (2 * m + e)) > 0).all(): st[tag + '_inadm'] += 1; continue
        lo, hi = W.interval(e, m)
        if hi - lo <= 0: st[tag + '_empty'] += 1; continue
        A = mp.pi / (2 * m + mp.mpf(e)); z = mp.e ** (2j * A); w = mp.e ** (1j * mp.mpf(e) * A)
        P = Pfun(z); C = float(-2 * mp.cot(A) * mp.im(P[0] + w * P[1]))
        st[tag + '_n'] += 1; st[tag + '_ok'] += abs(C - (lo + hi)) < 1e-8


def main(seed=11272):
    rng = random.Random(seed); st = Counter(); seen = set(); ex = []
    # (R1) cells of Z
    while len(seen) < 400 and st['R1_draws'] < 20000:
        st['R1_draws'] += 1
        X = 1 + 6 * rng.random() ** 1.5; v = rng.random(); G, s = toGs(X, v)
        o = orbit(s, 2 * G, 6000)
        if o is None: continue
        ks = tuple((a, b) for a, b, _ in o)
        if ks in seen or any(k not in (0, 1) for k, _ in ks): continue
        W = address(X, v)
        if W is None: st['R1_noaddr'] += 1; continue
        seen.add(ks); st['R1_n'] += 1
        ok = all(close(JO.pair(list(ks), z), rho(W, z)) for z in (JO.Z1, JO.Z2)); st['R1_ok'] += ok
        if len(ex) < 8: ex.append((W, len(ks)))
        if W:
            st['c1_n'] += 1; st['c1_miss'] += not close(JO.pair(list(ks), JO.Z1), rho(W[1:], JO.Z1))
            st['c3_n'] += 1; st['c3_miss'] += not close(JO.pair(list(ks), JO.Z1), rho(W, JO.Z1, lin=True))
        if set(W) & {'R', 'T'}:
            st['c2_n'] += 1; st['c2_miss'] += not close(JO.pair(list(ks), JO.Z1), rho(W, JO.Z1, swap=True))
        if st['R1_n'] <= 120: centre_check(list(ks), 2 * G, lambda z, W=W: rho(W, z, mp), st, 'R4Z')
        st['R1_maxlen'] = max(st['R1_maxlen'], len(W))
    # (R2) (¼, ½) staying cells
    seen2 = set()
    for _ in range(40):
        G = rng.uniform(0.25, 0.5); e = 2 * G
        for s in (np.arange(400) + rng.random()) / 400:
            o = orbit(s, e, 6000)
            if o is None: continue
            ks = tuple((a, b) for a, b, _ in o)
            if any(k not in (0, 1) for k, _ in ks): continue
            st['R2_launch'] += 1
            Gp, sp_ = 1 - G, 2 * G - s
            if not sp_ > 2 * Gp - 1: st['R2_noZ'] += 1; continue
            st['R2_inZ'] += 1
            if ks in seen2: continue
            seen2.add(ks)
            W = address(*toXv(Gp, sp_))
            if W is None: st['R2_noaddr'] += 1; continue
            st['R2_n'] += 1
            st['R2_ok'] += all(close(JO.pair(list(ks), z), J(rho(W, z), z)) for z in (JO.Z1, JO.Z2))
            if st['R2_n'] <= 120: centre_check(list(ks), e, lambda z, W=W: J(rho(W, z, mp), z, mp), st, 'R4Q')
    # (R3) climb inner words
    for _ in range(10):
        G = rng.uniform(0.25, 0.5); e = 2 * G
        for s in (np.arange(800) + rng.random()) / 800 * 0.4:
            o = orbit(s, e, 4000)
            if o is None: continue
            lv = [abs(a) for a, _, _ in o]
            if max(lv) < 2: continue
            V = visits(lv); top = max(v[0] for v in V); tops = [v for v in V if v[0] == top and lv[v[1]] == top]
            for (M, j0, j1) in tops:
                seg = o[j0:j1 + 1]; xe = seg[0][0] * e + seg[0][1]
                for sig in (1, -1):
                    mpd, et = map_visit(seg, e, M, sig)
                    if mpd is None or mpd[0] != (0, 0): continue
                    pt = sig * (seg[0][2] - xe)
                    if chain(pt, et, mpd, 4000) != 1: continue
                    Gt = et / 2
                    if Gt <= 0.5: st['R3_Gt<1/2'] += 1; continue
                    if not pt > 2 * Gt - 1: st['R3_notZ'] += 1; continue
                    W = address(*toXv(Gt, pt))
                    if W is None: st['R3_noaddr'] += 1; continue
                    st['R3_n'] += 1; st['R3_Gt>3/4_n'] += Gt > 0.75
                    ok = all(close(JO.pair(mpd[1:], z), rho(W, z)) for z in (JO.Z1, JO.Z2)); st['R3_ok'] += ok
                    st['R3_Gt>3/4_ok'] += ok and Gt > 0.75
    for k in sorted(st, key=str): print('  ', k, st[k])
    for x in ex: print('  ex', x)
    checks = dict(R1=st['R1_ok'] == st['R1_n'] >= 300,
                  R2=st['R2_ok'] == st['R2_n'] > 0 and st['R2_inZ'] >= 0.99 * st['R2_launch'],
                  R3=st['R3_ok'] == st['R3_n'] > 0,
                  R4=st['R4Z_ok'] == st['R4Z_n'] > 0 and st['R4Q_ok'] == st['R4Q_n'] > 0,
                  c1=st['c1_miss'] >= 0.95 * st['c1_n'], c2=st['c2_miss'] >= 0.95 * st['c2_n'], c3=st['c3_miss'] >= 0.95 * st['c3_n'])
    print(checks); ok = all(checks.values())
    json.dump(dict(stats={str(k): v for k, v in st.items()}, examples=ex, checks=checks, verdict='ALL_OK' if ok else 'FAIL'),
              open(OUT, 'w'), indent=1, default=str)
    print('ALL_OK' if ok else 'FAIL')


if __name__ == '__main__':
    main()
