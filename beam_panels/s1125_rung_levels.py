"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1125_rung_levels.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1125 — K = −1, step 2 (user's plan, re-aimed after the prior-art gate): the RUNGS AT EVERY SELF-SIMILAR LEVEL, at every finite panel,
in closed form — the phase-twisted renormalization of the boundary FORMULA ([RUNG-LEVELS]).

OBJECT. G ∈ (¼, ½), σ = 4(½ − G) = [0; c₁, c₂, c₃, c₄, …] with c₂, c₄, …, c_{2K−2} ≡ 0 (mod 4). In T_G ([CF-SELFSIM] iterated) the leg is
c₁ rungs on [ε₁, 1), then the leg at G²(σ) scaled into [0, ε₁): c₃ rungs, then …; rung (k, j) (level k = 0, 1, …; j < c_{2k+1}) is
the T_G cell ε₁⋯ε_k·[1 − (j+1)t_k, 1 − j t_k), t_k = [0; c_{2k+1}, …], ε_{k+1} = 1 − c_{2k+1} t_k; its word is the T_G orbit's.
Panel m, α = π/(2m + e), z = e^{2iα}, w = e^{ieα}, B(z) = (z − 1)⁻¹[[−(1+3z), −2z(1+z)], [2(1+z), z(z+3)]] (§s1106b (3)), Z = diag(1, z).
M_0 = I, M_{k+1} = M_k · B^{c_{2k+1}} · Z^{c_{2k+2}/4}. Rung word W_j's pair ([FOLD-FINITE]'s word): P_j = ((1+z)S_j + z^j, −2S_j − z^j),
S_j = (z^j − 1)/(z − 1). Centre C_{k,j} := −2 cot α · Im[(1, w)·M_k P_j]. Ends from the top: hi = 1; rung (k, j) := (C_{k,j} − hi, hi),
then hi ← its lower end.
CLAIM ([RUNG-LEVELS] · MEASURED). At panel m, rung (k, j)'s cell is EXACTLY that interval whenever its word is admissible (every label
cos(xα) > 0) and every lower end down to it is > 0. Level 0 is [FOLD-FINITE] (C_{0,j} = s_j + s_{j+1}; PROVED ⊕ AUDITED s1125).
What is PROVED (algebra) for k ≥ 1: (i) the copied rung's pair is M_k P_j — checked symbolically here ((P) below; it is [GLUE-PRODUCT]'s
pair copying, §s1106b, AUDITED at class points; at generic G via [CF-SELFSIM] (S)'s word-level copy — not written out); (ii) a closed
cell's centre is −2cot α Im[(1, w)P] and adjacent cells share ends, so the ends are alternating sums of centres ([NCYL-787]'s algebra);
hence (iii) the TWISTED form: C_{k,j} = Re λ_k · C_j(e′_k) + Im λ_k · R_j(e′_k), λ_k = (M_k)₀₀ + w(M_k)₁₀, w′_k = ((M_k)₀₁ + w(M_k)₁₁)/λ_k =
e^{ie′_kα} (|w′| = 1: B, Z preserve the circle), C_j the level-0 centre, R_j its Re-companion. NOT proved: that the copied rungs EXIST and
TILE under the stated condition (the analogue of [FOLD-FINITE]'s binding analysis) — that is the measured part.
CHECKS (post hoc: found in scratch `data/scratch/s1125/levelk.py`, `level2_sweep.py` the same session, then frozen here).
  (P) P(copied word) = M_k P_j as rational functions of z (sympy), every rung at levels 1, 2 of the (P)-grid; and P_j's closed form = the
      word's pair. (E) the interval = exact fan_cons cell (Word.interval, float; formula in mpmath dps 50) to 1e−9 on every row of the
      sweep with the condition. Controls (must FIRE): (c1) rows with a lower end ≤ 0 mismatch; (c2) the AFFINE copy (NCYL-780's object:
      level-0 ends at e′ scaled into the copy's top interval) misses at finite m on level ≥ 1 rows.
PRIOR ART: [NCYL-780] (affine copy fails, residual ∝ α²: (c2) here); [NCYL-787] (the twisted END identity, one step, class points,
  c₁ ≤ 2, m = 1 — this is its extension to generic G, all levels, closed-form rungs, with the measured validity condition);
  [GLUE-PRODUCT] / [GLUE-PRODUCT-K] (the matrix product for the gluing pair V at class points); [CF-SELFSIM] (the T_G levels);
  [FOLD-FINITE] (level 0). rulings.py --grep "twist" / "copied block" / "every level" → NCYL-780, NCYL-787 only.
DATA: data_index --grep rung → none.
Usage: probes/s1125_rung_levels.py → data/s1125_rung_levels.json
"""
import json, math, random, sys
from collections import Counter
import numpy as np
import mpmath as mp
import sympy as sp

from s1125_word_region_census import Word
from s1125_fold_finite import s_i

mp.mp.dps = 50
OUT = 'data/s1125_rung_levels.json'


def cf_val(d):
    x = 0.0
    for a in reversed(d):
        x = 1 / (a + x)
    return x


def tg_word(s, e, cap=200000):
    k1 = k2 = 0; p = s; ks = []
    for _ in range(cap):
        sg = 1 if p > 0 else -1; k1n = -k1 + sg; F = -p + k1n * e - k2; d = round(F / (2 * sg)); k2n = -k2 - 2 * sg * d
        p = -p + 2 * (k1n * e + k2n); k1, k2 = k1n, k2n; ks.append((k1, k2))
        if k1 == 0 and k2 == 0:
            return ks
    return None


def rung(i):
    ks = []
    for j in range(1, i + 1): ks += [(1, 2 * j - 2), (0, 2 * j)]
    ks += [(1, 2 * i), (0, 2 * i)]
    for j in range(i, 0, -1): ks += [(1, 2 * j - 2), (0, 2 * j - 2)]
    return ks


def to_word(ks):
    sg = []; dl = []; k1 = k2 = 0
    for a, b in ks:
        s_ = a + k1; d = -(b + k2) // (2 * s_); sg.append(s_); dl.append(d); k1, k2 = a, b
    return Word(sg, dl)


def tg_cells(digs, levels):
    out = []; scale = 1.0
    for k in range(levels):
        tk = cf_val(digs[2 * k:] + [1] * 14); ck = digs[2 * k]
        for j in range(ck):
            out.append((k, j, scale * (1 - (j + 1) * tk), scale * (1 - j * tk)))
        scale *= 1 - ck * tk
    return out


def B_mp(z):
    d = z - 1
    return mp.matrix([[-(1 + 3 * z) / d, -2 * z * (1 + z) / d], [2 * (1 + z) / d, z * (z + 3) / d]])


def P_closed(j, z):
    S = (z ** j - 1) / (z - 1) if j else 0
    return mp.matrix([(1 + z) * S + z ** j, -2 * S - z ** j])


def pair_sym(ks, z):
    P = [0, 0]
    for nu, (k1, k2) in enumerate(ks, 1):
        P[k1] += (-1) ** nu * z ** sp.Rational(k2, 2)
    return sp.Matrix(P)


def check_pairs(n=16, seed=11253):
    """(P): symbolic P(copied word) = M_k P_j at levels 1, 2; and P_j closed form = the word's pair."""
    z = sp.symbols('z')
    Bs = lambda z: sp.Matrix([[-(1 + 3 * z), -2 * z * (1 + z)], [2 * (1 + z), z * (z + 3)]]) / (z - 1)
    rng = random.Random(seed); ok = bad = 0
    for j in range(6):                                    # closed form of P_j
        Pj = pair_sym(rung(j), z)
        Sj = sum(z ** k for k in range(j))
        if sp.simplify(Pj - sp.Matrix([(1 + z) * Sj + z ** j, -2 * Sj - z ** j])) != sp.zeros(2, 1): bad += 1
        else: ok += 1
    for _ in range(n):
        digs = []
        for k in range(2): digs += [rng.randint(1, 4), 4 * rng.randint(1, 2)]
        digs += [rng.randint(1, 4)]
        sig = cf_val(digs + [1] * 14); e = 1 - sig / 2
        M = sp.eye(2)
        for (k, j, lo, hi) in tg_cells(digs, 3):
            if k == 0: continue
            Mk = sp.eye(2)
            for l in range(k): Mk = Mk * Bs(z) ** digs[2 * l] * sp.diag(1, z ** (digs[2 * l + 1] // 4))
            ks = tg_word((lo + hi) / 2, e)
            d = sp.simplify(pair_sym(ks, z) - Mk * pair_sym(rung(j), z))
            if d == sp.zeros(2, 1): ok += 1
            else: bad += 1
    return ok, bad


def sweep(trials=80, levels=3, ms=(8, 16, 32, 64, 128, 256, 1024), seed=7):
    rng = random.Random(seed); st = Counter(); c2 = Counter(); ex = []
    for _ in range(trials):
        digs = []
        for k in range(levels): digs += [rng.randint(1, 4), 4 * rng.randint(1, 2)]
        digs += [rng.randint(1, 4)]
        sig = cf_val(digs + [1] * 14); G = 0.5 - sig / 4; e = 2 * G
        cells = tg_cells(digs, levels)
        Ws = [to_word(tg_word((lo + hi) / 2, e)) for (_, _, lo, hi) in cells]
        for m in ms:
            A = mp.pi / (2 * m + mp.mpf(e)); a = float(A); z = mp.e ** (2j * A); w = mp.e ** (1j * mp.mpf(e) * A); cot = mp.cot(A)
            M = mp.eye(2); hi = mp.mpf(1); kp = 0; top_k = mp.mpf(1); broken = False
            for idx, (k, j, _, _) in enumerate(cells):
                if k != kp:
                    M = M * B_mp(z) ** digs[2 * kp] * mp.matrix([[1, 0], [0, z ** (digs[2 * kp + 1] // 4)]]); kp = k; top_k = hi
                Y = M * P_closed(j, z); lo = -2 * cot * mp.im(Y[0] + w * Y[1]) - hi
                W = Ws[idx]; adm = bool((np.cos((W.k1 * e + W.k2) * a) > 0).all())
                elo, ehi = W.interval(e, m) if adm else (float('nan'),) * 2
                ok = adm and abs(elo - float(lo)) < 1e-9 and abs(ehi - float(hi)) < 1e-9
                if not broken:
                    st[(k, 'adm' if adm else 'inadm', 'lo>0' if lo > 0 else 'lo<=0', 'ok' if ok else 'MISS')] += 1
                    if adm and lo > 0 and not ok and len(ex) < 6: ex.append((digs, m, k, j, float(lo), float(hi), elo, ehi))
                    if ok and k >= 1:
                        # (c2) affine copy: level-0 ends at e' scaled into [0, top_k)
                        lam = M[0, 0] + w * M[1, 0]; wp = (M[0, 1] + w * M[1, 1]) / lam; ep = float(mp.arg(wp) / A)
                        aff_hi = float(top_k) * s_i(j, ep, a); aff_lo = float(top_k) * s_i(j + 1, ep, a)
                        c2['n'] += 1; c2['miss'] += abs(aff_lo - elo) > 1e-9 or abs(aff_hi - ehi) > 1e-9
                    if not ok: broken = True
                hi = lo
    return st, c2, ex


def main():
    okP, badP = check_pairs()
    print('(P) pair identities (closed P_j and copied words, levels 1-2): %d ok, %d bad' % (okP, badP))
    st, c2, ex = sweep()
    for k, v in sorted(st.items(), key=str): print('  ', k, v)
    good = sum(v for k, v in st.items() if k[1] == 'adm' and k[2] == 'lo>0' and k[3] == 'ok')
    badE = sum(v for k, v in st.items() if k[1] == 'adm' and k[2] == 'lo>0' and k[3] == 'MISS')
    fire1 = sum(v for k, v in st.items() if k[2] == 'lo<=0' and k[3] == 'MISS')
    print('(E) condition rows exact: %d, mismatched: %d' % (good, badE))
    print('(c1) lo<=0 rows mismatching: %d (FIRES if > 0)' % fire1)
    print('(c2) affine copy misses: %d/%d level>=1 rows (FIRES if > 0)' % (c2['miss'], c2['n']))
    for x in ex: print('  miss:', x)
    json.dump(dict(P=(okP, badP), E={str(k): v for k, v in st.items()}, c2=dict(c2), misses=ex), open(OUT, 'w'), indent=1, default=str)
    print('ALL_OK' if badP == 0 and badE == 0 and fire1 > 0 and c2['miss'] > 0 else 'FAIL')


if __name__ == '__main__':
    main()
