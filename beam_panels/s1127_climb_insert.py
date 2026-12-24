"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1127_climb_insert.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1127 — queue `s1126-c`: the CLIMB CELLS of the (¼, ½) leg as INSERTIONS. A climbing T_G word is a staying word S with a
higher-pair excursion Y inserted at S's would-be close; under [TG-PAIRS]' label map ψ_M the excursion's top visit is a staying word
W̃ of T_{G̃}, G̃ = {(2M + 1)G} or 1 − that ([CLIMB-INSERT]).

OBJECT. T_G (tg_word convention: e = 2G ∈ (½, 1), launch p₀ = s, letters (k₁, k₂), label x = k₁e + k₂, p′ = −p + 2x). Level |k₁|;
pair M = levels {M, M + 1}; a VISIT to pair M = a maximal run of steps inside it. f(W) := Σ_ν (−1)^ν e^{iαx_ν} (ν = 1..L), so for a
staying word f = (1, w)·P(W) (§s1126 (3)); the finite-panel centre identity reads lo + hi = −2cot α · Im f.
(P1) EXIT LEMMA — PROVED (hand, s1127): G ∈ (0, ½). Every step leaving pair 0 upward (levels 0 → 1 → 2) leaves from p ∈ (e − 1, 0)
     after the letter (1, 0); so the down alternative is the close (0, 0). [p > 0 before, p′ < 0 after, |x − p|, |x − p′| < 1 ⇒
     |x| < 1 ⇒ x = e (k₂ = 0); the nearest point of 2ℤ to p′ ∈ (e − 1, 0) is 0.]
(P2) INSERTION FORM (P1 ⊕ [LEG-PAL]): climber = S⁻ · Y · S, S := S⁻·(0, 0), S⁻ = the pair-0 prefix up to that letter, S⁻ and Y
     palindromes, |Y| odd; S a NON-EMPTY T_G staying cell (Word.interval at m = None). Hence f(climber) = 2 f(S) − 1 − f(Y) and
     lo + hi = 2 C_S + 2cot α · Im f(Y) at every finite panel where the climb cell is non-empty.
(P3) TOP VISIT — MEASURED: a visit to the top pair M, entered from below with label x_e, maps under ψ_M: x̃ = σ(x − x_e) (σ = ±1)
     to (0, 0)·W̃₁⋯W̃_r, W̃₁ = tg_word(p̃, ẽ), p̃ = σ(p_entry − x_e), each next W̃ relaunched from the last one's final p (a relaunch
     chain); ẽ ≡ ±(2M + 1)e (mod 2) ([TG-PAIRS]).
(P6) ORBIT — MEASURED: P(S) and P(W̃) in the ⟨B, Z, J⟩-orbit of u ([JBZ-ORBIT]'s search, s1126_j_orbit.find), by G̃ zone.
PRE-REGISTERED (s1127). Found in scratch (`data/scratch/s1127/`: top_test.py 5695/6030 top visits single-W̃ match; classify.py C1
  44.6 % of climbing launches; centre_climb.py 194/194; wouldbe.py 3683/3683; wt_orbit*.py S 3/3, W̃ G̃ < ¾ 13/13, G̃ > ¾ 1/7 without
  T, the misses (1,0)(0,2)-runs = TⁿJ(u) with T: v ↦ v + (z, −1)). OUT OF SAMPLE here, fresh seed 11271: 30 G ∈ (¼, ½) uniform,
  1200 launches each, s ∈ (0, 0.4) stratified, cap 4000 steps. Predictions:
  (P1) 100 % of pair-0 up-exits; (P2) 100 % insertion form ⊕ palindromes, ≥ 99 % S non-empty in T_G; (P3) ẽ ≡ ±(2M + 1)e 100 %,
  single W̃ ≥ 90 % of top visits, relaunch chain (any r) ≥ 93 %; (P4) DESCRIPTIVE measure classes (C1 = simple one-excursion with a
  single W̃; MULTI = intermediate pair visits longer than one step; CUT = simple, top visit not a chain); (P5) centre identity
  100 % of non-empty climbing words at m ∈ {16, 48, 96}, and (P2)'s C1 formula 100 % of non-empty C1 cells;
  (P6) S found 100 % (L ≤ 150); W̃ with G̃ < ¾ found ≥ 80 % (L ≤ 150); G̃ > ¾ DESCRIPTIVE (⟨B, Z, J⟩ alone; then ⊕ T-power prefix).
  Controls (must FIRE): (c1) ẽ replaced by ẽ ± 2e (the (2M − 1)/(2M + 3) chart): single-W̃ match ≤ 5 %; (c2) (P5) with 2C_S → C_S
  misses every non-empty C1 cell; (c3) the up-exit alternative read from p + 1 instead of p is not the close on ≥ 50 %.
  Could it come out otherwise? (P2): the climb could leave pair 0 from a non-central block, or the return could differ from S;
  (P3): the shifted tests ([TG-PAIRS] (2)) can cut a T̃ word anywhere — 5.6 % of top visits in scratch were not single words.
PRIOR ART: [TG-PAIRS] (labels/translations per pair; the cut is not derived); [LEG-PAL]/[MEANDER-CL] (palindromes, region chain,
  gates — (P1) is its gate statement in tg coordinates); [TG-DOORWORD] (staying cells on (1/6, ¼) as itineraries of [TG-ORBIT] cells
  — the staying analogue); [CLIMB-OVERSTEP] (§s983 (6)); [J-AFFINE], [JBZ-ORBIT] (s1126). rulings.py --grep climb / insertion /
  excursion → nothing on climb words as insertions. DATA: data_index --grep climb → none.
OUTCOME (s1127, run 1, seed 11271) — FAIL on four pre-registered items; the core holds.
  MET: (P1) 10 338/10 338; (P2) form ⊕ palindromes 7 371/7 371; (P3) ẽ ≡ ±(2M + 1)e 43 162/43 162; (P5) identity AND the C1
  formula 10 822/10 822 (1 178 empty); (P6) W̃ G̃ < ¾ 16/16 (z₂ 20/20); controls (c1) ≤ 5 %, (c2) 10 822/10 822 FIRE.
  NOT MET: (P2) S non-empty in T_G 3 923/7 371 (53 %, predicted ≥ 99 %) — the premise was wrong: S is a FORMAL closing word,
    mostly a rung word W_i whose own cell is absent at that G (W₁ non-empty 2 878, empty 2 250); its pair is z-only, so the formula
    does not need it to exist. (P3) single W̃ 17 579/21 581 = 81.5 % (predicted ≥ 90 %); no relaunch chain with r ≥ 2 occurred.
    POST HOC (data/scratch/s1127/posthoc.py): 94.6 % (4 881/5 157) on words with ONE top visit, 77 % (12 698/16 424) on words
    with several — the deficit is the multi-room walk (the [TG-PAIRS] cut). (P6) S found 10/12 (predicted 100 %): POST HOC the 2
    misses are the rungs W₁₇, W₂₀, and the rung pair is exactly Bⁱ(u) (checked i = 1, 2, 3, 15, 17, 20) — a search-depth artifact.
    (c3) could not fire as designed ((p + 1)/2 ∈ (e/2, ½) always rounds to 0) — an invalid control; (P1) rests on its proof.
  DESCRIPTIVE: classes of climbing launches C1 59.1 %, MULTI 35.6 %, CUT 2.8 %, capped 2.5 %; W̃ G̃ > ¾: 4/9 by ⟨B, Z, J⟩, +1 by a
    Tᵏ prefix, 4 miss (long (1,0)(0,2)-runs); 52 W̃ longer than 150 not searched.
  → general_triangles.md §s1127.
Usage: probes/s1127_climb_insert.py → data/s1127_climb_insert.json
"""
import json, math, random, sys
from collections import Counter
import numpy as np

from s1125_word_region_census import Word
import s1126_j_orbit as JO

OUT = 'data/s1127_climb_insert.json'


def orbit(s, e, cap, k1=0, k2=0):
    p = s; out = []
    for _ in range(cap):
        sg = 1 if p > 0 else -1; k1n = -k1 + sg; F = -p + k1n * e - k2; d = round(F / (2 * sg)); k2n = -k2 - 2 * sg * d
        p = -p + 2 * (k1n * e + k2n); k1, k2 = k1n, k2n; out.append((k1, k2, p))
        if k1 == 0 and k2 == 0:
            return out
    return None


def visits(lv):
    out = []
    for j in range(len(lv) - 1):
        pr = min(lv[j], lv[j + 1])
        if out and out[-1][0] == pr: out[-1][2] = j + 1
        else: out.append([pr, j, j + 1])
    return out


def chain(pt, et, mapped, cap):
    i, p, r = 1, pt, 0
    while i < len(mapped):
        o = orbit(p, et, min(cap, len(mapped) - i + 1))
        if o is None: return 0
        W = [(a, b) for a, b, _ in o]
        if mapped[i:i + len(W)] != W: return 0
        i += len(W); p = o[-1][2]; r += 1
    return r


def map_visit(seg, e, M, sig, et_force=None):
    xe = seg[0][0] * e + seg[0][1]
    xs = [sig * (a * e + b - xe) for a, b, _ in seg]; lvl = [abs(a) - M for a, _, _ in seg]
    et = [x for x, l in zip(xs, lvl) if l == 1][0] % 2 if et_force is None else et_force
    mp = []
    for x, l in zip(xs, lvl):
        k = x - l * et
        if abs(k - round(k)) > 1e-7 or round(k) % 2: return None, et
        mp.append((l, int(round(k))))
    return mp, et


def fsum(word, e, al):
    x = np.array([a * e + b for a, b in word], float)
    alt = np.where(np.arange(1, len(word) + 1) % 2 == 1, -1.0, 1.0)
    return complex(np.sum(alt * np.exp(1j * al * x)))


def to_word(ks):
    sg, dl, a0, b0 = [], [], 0, 0
    for a, b in ks:
        g = a + a0; sg.append(g); dl.append((-b0 - b) // (2 * g)); a0, b0 = a, b
    return Word(sg, dl)


def main(seed=11271, NG=30, NS=1200, cap=4000):
    rng = random.Random(seed); st = Counter(); cls = Counter(); Wt = {}; Ss = {}; c1cells = []
    for _ in range(NG):
        G = rng.uniform(0.25, 0.5); e = 2 * G
        for s in (np.arange(NS) + rng.random()) / NS * 0.4:
            o = orbit(s, e, cap)
            if o is None: cls['capped'] += 1; continue
            lv = [abs(a) for a, _, _ in o]
            if max(lv) < 2: cls['stay'] += 1; continue
            ks = [(a, b) for a, b, _ in o]
            # (P1)
            t0 = next(t for t in range(1, len(o) - 1) if lv[t - 1] == 0 and lv[t] == 1 and lv[t + 1] == 2)
            for t in range(1, len(o) - 1):
                if lv[t - 1] == 0 and lv[t] == 1 and lv[t + 1] == 2:
                    p = o[t][2]; st['P1_n'] += 1
                    st['P1_ok'] += (ks[t] == (1, 0) and e - 1 < p < 0 and 2 * round(p / 2) == 0)
                    st['c3_fire'] += 2 * round((p + 1) / 2) != 0
            # (P2)
            Sm = ks[:t0 + 1]; S = Sm + [(0, 0)]; n = len(Sm); Y = ks[n:len(ks) - len(S)]
            form = ks == Sm + Y + S and Sm == Sm[::-1] and Y == Y[::-1] and len(Y) % 2 == 1
            st['P2_n'] += 1; st['P2_ok'] += form
            if not form: continue
            lo, hi = to_word(S).interval(e, None); st['P2_S_nonempty'] += hi > lo
            Ss.setdefault(tuple(S), G)
            # (P3) top visit(s); classes
            V = visits(lv); top = max(v[0] for v in V); tops = [v for v in V if v[0] == top]
            pairs = [v[0] for v in V]; up = pairs[:pairs.index(top)]
            simple = (len(tops) == 1 and pairs.count(0) == 2 and up == list(range(len(up)))
                      and all(v[2] - v[1] == 1 for v in V if 0 < v[0] < top))
            res_top = None
            for (M, j0, j1) in tops:
                if lv[j0] != M: continue
                seg = o[j0:j1 + 1]; st['P3_n'] += 1; best = 0; info = None
                for sig in (1, -1):
                    mp, et = map_visit(seg, e, M, sig)
                    if mp is None or mp[0] != (0, 0) or mp[-1] != (0, 0): continue
                    m2 = (2 * M + 1) * e
                    st['P3_lat_ok' if min(abs((et - m2) % 2), abs((et + m2) % 2), 2 - abs((et - m2) % 2), 2 - abs((et + m2) % 2)) < 1e-9 else 'P3_lat_BAD'] += 1
                    r = chain(sig * (seg[0][2] - (seg[0][0] * e + seg[0][1])), et, mp, cap)
                    if r and (best == 0 or r < best): best = r; info = (M, sig, et, mp)
                    for d in (2 * e, -2 * e):                                          # (c1)
                        mpc, _ = map_visit(seg, e, M, sig, (et + d) % 2)
                        if mpc is not None and mpc[0] == (0, 0):
                            st['c1_n'] += 1; st['c1_match'] += chain(sig * (seg[0][2] - (seg[0][0] * e + seg[0][1])), (et + d) % 2, mpc, cap) == 1
                st['P3_single'] += best == 1; st['P3_chain'] += best >= 1
                res_top = info if best == 1 else res_top
            if not simple: cls['MULTI'] += 1
            elif res_top is None: cls['CUT'] += 1
            else:
                cls['C1'] += 1; M, sig, et, mp = res_top
                Wt.setdefault(tuple(mp[1:]), (M, round(et / 2, 6)))
                if len(c1cells) < 4000: c1cells.append((G, ks, S, Y))
    # (P5)
    for G, ks, S, Y in c1cells:
        e = 2 * G; W = to_word(ks)
        for m in (16, 48, 96):
            lo, hi = W.interval(e, m)
            if hi - lo <= 1e-12: st['P5_empty'] += 1; continue
            al = math.pi / (2 * m + e); cot = 1 / math.tan(al)
            C = -2 * cot * fsum(ks, e, al).imag
            CS = -2 * cot * fsum(S, e, al).imag
            C1f = 2 * CS + 2 * cot * fsum(Y, e, al).imag
            st['P5_n'] += 1; st['P5_id_ok'] += abs(C - (lo + hi)) < 1e-8; st['P5_C1_ok'] += abs(C1f - (lo + hi)) < 1e-8
            st['c2_miss'] += abs(C1f - CS - (lo + hi)) > 1e-8
    # (P6)
    table = JO.build_table(); tv = np.array([JO.Z1, -1])
    for S in Ss:
        if len(S) > 150: continue
        r = JO.find(JO.pair(list(S), JO.Z1), table); st[('P6_S', 'found' if r else 'MISS')] += 1
    for W, (M, gt) in Wt.items():
        if len(W) > 150: st[('P6_W', 'long')] += 1; continue
        z = 'Gt>3/4' if gt > 0.75 else 'Gt<3/4'
        P = JO.pair(list(W), JO.Z1); r = JO.find(P, table)
        st[('P6_W', z, 'found' if r else 'MISS')] += 1
        if r:
            st['P6_z2_n'] += 1; st['P6_z2_ok'] += np.abs(JO.pair(list(W), JO.Z2) - r[0] * JO.apply(r[1], JO.Z2)).max() < 1e-7
        elif z == 'Gt>3/4':                                                            # T-power prefix (descriptive)
            g, u = JO.gens(JO.Z1); hit = None
            for kk in sorted(range(-150, 151), key=abs):
                for sgn in (1, -1):
                    w = table.get(JO.kf(sgn * P - kk * tv))
                    if w is not None: hit = (kk, w); break
                if hit: break
            st[('P6_W', z, 'T^k-prefix found' if hit else 'T^k-prefix MISS')] += 1
    ncl = sum(v for k, v in cls.items() if k != 'stay')
    for k in sorted(st, key=str): print('  ', k, st[k])
    print('classes', dict(cls), {k: round(v / ncl, 4) for k, v in cls.items() if k != 'stay'})
    S6f = st[('P6_S', 'found')]; S6n = S6f + st[('P6_S', 'MISS')]
    W6f = st[('P6_W', 'Gt<3/4', 'found')]; W6n = W6f + st[('P6_W', 'Gt<3/4', 'MISS')]
    checks = dict(
        P1=st['P1_ok'] == st['P1_n'] > 0,
        P2=st['P2_ok'] == st['P2_n'] > 0 and st['P2_S_nonempty'] >= 0.99 * st['P2_ok'],
        P3=st['P3_lat_BAD'] == 0 and st['P3_single'] >= 0.90 * st['P3_n'] and st['P3_chain'] >= 0.93 * st['P3_n'],
        P5=st['P5_id_ok'] == st['P5_n'] > 0 and st['P5_C1_ok'] == st['P5_n'],
        P6=S6f == S6n > 0 and W6f >= 0.80 * W6n > 0,
        c1=st['c1_match'] <= 0.05 * max(st['c1_n'], 1), c2=st['c2_miss'] == st['P5_n'], c3=st['c3_fire'] >= 0.5 * st['P1_n'])
    print(checks); ok = all(checks.values())
    json.dump(dict(stats={str(k): v for k, v in st.items()}, classes=dict(cls), checks=checks,
                   verdict='ALL_OK' if ok else 'FAIL'), open(OUT, 'w'), indent=1, default=str)
    print('ALL_OK' if ok else 'FAIL')


if __name__ == '__main__':
    main()
