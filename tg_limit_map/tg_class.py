"""[Deposit] Helper: walk(e, s, cap), the leg walk of the limit calculus, imported by above_half.py as ground truth (and by fig_selfsim.py's
unused fig3). Paper I: "The limit map of perpendicular beams in right triangles I: the integer atlas and the finite points".
Research name: probes/s983_tg_class.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under
tg_limit_map/) and this paragraph. Only walk is used here.

s983 — queue s980-b: the STAYING finite points of T_G (= the α → 0 limit calculus, Theorem K) in (¼, ½) are exactly the CF class
σ = 4(½ − G) = [0; c₁, c₂, …, c_{2n}] with c₂, c₄, …, c_{2n−2} ≡ 0 and c_{2n} ≡ 1 (mod 4), with c₁ + c₃ + … + c_{2n−1} + 1 cells; and a
staying cell is always IN-RANGE (every step δ ≤ 0), at every G ∈ (0, 1). (general_triangles.md §s983.)
OBJECT: split_fans (probes/s979_limit_census.py), the EXACT limit calculus (state (k₁, k₂, p), step sg·(M + δ)); a cell STAYS iff |k₁| ≤ 1 at
every step (= the orbit never leaves region R^(0) of §s982 (1)). walk() below is the same step, stopping at the first |k₁| ≥ 2 (CLIMB).
PRE-REGISTERED (s983, before any run of this file; the scratch runs data/scratch/s983/stay_vs_inrange.py, cell_level.py (q ≤ 80 / 60 / 40)
had already shown (C1) and (C5) at smaller range):
 (C1) Lemma 0: over every G = p/q ∈ (0, 1), q ≤ Q1, every closing cell with |k₁| ≤ 1 throughout has δ ≤ 0 at every step.
 (C2) (A): every G ∈ (¼, ½), q ≤ Q2, whose σ is in the class: split_fans finds NO open measure, every cell stays, and the cell count is
      c₁ + c₃ + … + c_{2n−1} + 1 (read off the even-length expansion ending ≡ 1).
 (C3) (B): every rational G ∈ (¼, ½), q ≤ Q3, NOT in the class: at the midpoint of the PREDICTED bad piece the walk does what the case says —
      cases by the even-length-free canonical expansion, levels k = 0..n renormalized while c_{2k+2} ≡ 0 (4) and digits remain:
        (a1) c_{2n} ≡ 1, t > 0     → CLIMB on s″ ∈ (1 − t, 1);
        (a2) c_{2n} ≡ 2 / 3       → CLIMB on s″ ∈ (0, 1 − t/2) / (0, (1 − t)/2);
        (b)  expansion ends at an even index with c_{2n} ≡ 0 (t = 0) → NEVER CLOSES (escape) on s″ ∈ (0, 1);
      with s = (Π_{k ≤ n} ε^(k))·s″, ε^(k) = 1 − c_{2k+1}σ_k. Pass = the predicted outcome at the midpoint, every G.
 (C4) CONTROL: the class with the even digits ≡ 2 (mod 4) instead of 0 (same c_{2n} ≡ 1) — the same "all stay" test must FAIL on a positive
      share (else the congruence does not bite).
 SCORING NOTE (post hoc, s983, stated before the re-run): the first run scored (C3) at the piece MIDPOINT only and logged 8 "fails"
 (σ = [0; 1, 4k + 2, 1, 2]), all ('tie', ·) — the midpoint lies ON a cut, not an outcome; at the 6 points j/7 of the same pieces all 48
 walks climb. The re-run scores the 6 points j/7 (j = 1..6) of every predicted piece: pass = every non-tie outcome as predicted, ≥ 1 non-tie.
 Read off, NOT a proof target: (C5) at every finite point in (¼, ½), q ≤ Q5: in-range ⇔ every cell stays; every climbing cell is over-step.
 Could come out otherwise: (C2) a class point with a climbing/open piece or a wrong count; (C3) a predicted climb that closes, a predicted
 escape that closes, or a climb of the wrong kind; (C4) 0 failures.
PRIOR ART: rulings.py --grep 'in-range', 'finite point', 'over-step', 'first level pair', 'c₁ + c₃' → [NCYL-752]/[NCYL-753] (the census and the
over-step negative this sharpens), [CPRIME-025] (the irrational count c₁ + … + 2, finite-a₁ mismatch), nothing on a rational characterization;
claims [CF-BOTTOM], [CF-SELFSIM] (irrational σ; ↓s980 extends on in-range cells), [TG-COUNT-NT] (irrational count); §s980 (2) (R6) — the
MEASURED statement this proves; cf_width_laws.md §s663 (11′) (base pieces, climb part, not audited).
DATA: data_index.py --grep finite → none; data/s980_selfsim_towers.json (the (R6) census, q ≤ 200) — not re-read, recomputed here.
Usage: python probes/s983_tg_class.py [Q1=40] [Q2=200] [Q3=200] [Q5=80] → data/s983_tg_class.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import json
import math
import sys
import time
from fractions import Fraction as Fr
from math import gcd

from limit_census import split_fans


def cf(x):
    out = []
    while x:
        x = 1 / x
        a = math.floor(x)
        out.append(a)
        x -= a
    return out


def class_expansion(sig, even_res=0):
    """the even-length expansion of σ with even digits ≡ even_res (mod 4) except the last ≡ 1; None if none."""
    c = cf(sig)
    alts = [c]
    if c[-1] > 1:
        alts.append(c[:-1] + [c[-1] - 1, 1])
    for a in alts:
        if len(a) % 2 == 0 and all(a[i] % 4 == even_res for i in range(1, len(a) - 1, 2)) and a[-1] % 4 == 1:
            return a
    return None


def walk(e, s, cap):
    """limit-calculus leg walk from (0, 0, s): ('close', ℓ) | ('climb', step) | ('tie', step) | ('cap', cap)."""
    k1, k2, p = 0, 0, s
    for n in range(cap):
        if p == 0:
            return ('tie', n)
        sg = 1 if p > 0 else -1
        k1n = -k1 + sg
        F = -p + k1n * e - k2
        delta = math.floor(F / (2 * sg) + Fr(1, 2))
        tn = F - 2 * sg * delta
        if abs(tn) >= 1:
            return ('tie', n)
        k2n = -k2 - 2 * sg * delta
        if k1n == 0 and k2n == 0:
            return ('close', n + 1)
        if k1n not in (0, 1):
            return ('climb', n + 1)
        p = -p + 2 * (k1n * e + k2n)
        k1, k2 = k1n, k2n
    return ('cap', cap)


def cell_stats(st):
    k1, mk, md = 0, 0, -10 ** 9
    for sg, d in st:
        k1 = -k1 + sg
        mk = max(mk, abs(k1))
        md = max(md, d)
    return mk, md


def predict_bad(sig):
    """case and bad s-interval for rational σ ∈ (0,1) not in the class (canonical expansion); None if in the class."""
    E = Fr(1)
    while True:
        c = cf(sig)
        if len(c) == 1:
            return None                                   # [0; a] = [0; a−1, 1]: class
        c1, c2 = c[0], c[1]
        t = _val(c[2:])
        eps = 1 - c1 * sig
        if c2 % 4 == 0 and t > 0:
            E *= eps
            sig = t
            continue
        E *= eps
        r = c2 % 4
        if r == 1:
            if t == 0:
                return None
            return 'a1', E * (1 - t), E
        if r == 2:
            return 'a2', Fr(0), E * (1 - t / 2)
        if r == 3:
            return 'a2', Fr(0), E * (1 - t) / 2
        return 'b', Fr(0), E                              # r == 0, t == 0


def _val(d):
    x = Fr(0)
    for a in reversed(d):
        x = 1 / (a + x)
    return x


def rationals(lo, hi, qmax):
    for q in range(2, qmax + 1):
        for p in range(1, q):
            if gcd(p, q) == 1 and lo < Fr(p, q) < hi:
                yield Fr(p, q)


def main(Q1=40, Q2=200, Q3=200, Q5=80):
    t0 = time.time()
    out = {}
    # (C1)
    n_stay = n_bad = 0
    for G in rationals(Fr(0), Fr(1), Q1):
        closed, _ = split_fans(2 * G, cap=1500, maxpieces=20000)
        for lo, hi, st in closed:
            mk, md = cell_stats(st)
            if mk <= 1:
                n_stay += 1
                n_bad += md > 0
    out['C1'] = dict(stay_cells=n_stay, with_delta_pos=n_bad, holds=n_bad == 0)
    print('C1', out['C1'], flush=True)
    # (C2) and (C4)
    for key, res in (('C2', 0), ('C4', 2)):
        rows, fails = 0, []
        for G in rationals(Fr(1, 4), Fr(1, 2), Q2):
            a = class_expansion(4 * (Fr(1, 2) - G), res)
            if a is None:
                continue
            rows += 1
            closed, opened = split_fans(2 * G, cap=8 * G.denominator + 20, maxpieces=40000)
            stays = all(cell_stats(st)[0] <= 1 for _, _, st in closed)
            pred = sum(a[0::2]) + 1
            if opened or not stays or (res == 0 and len(closed) != pred):
                fails.append((str(G), a, str(opened), stays, len(closed), pred))
        out[key] = dict(points=rows, fails=len(fails), sample=fails[:8])
        print(key, rows, len(fails), fails[:3], flush=True)
    # (C3)
    rows, fails, cases = 0, [], {}
    for G in rationals(Fr(1, 4), Fr(1, 2), Q3):
        sig = 4 * (Fr(1, 2) - G)
        pb = predict_bad(sig)
        if (pb is None) != (class_expansion(sig) is not None):
            fails.append((str(G), 'predicate mismatch'))
            continue
        if pb is None:
            continue
        rows += 1
        case, lo, hi = pb
        want = 'climb' if case != 'b' else 'cap'
        cases[case] = cases.get(case, 0) + 1
        outs = [walk(2 * G, lo + (hi - lo) * Fr(j, 7), cap=40 * G.denominator + 200)[0] for j in range(1, 7)]
        real = [o for o in outs if o != 'tie']
        if not real or any(o != want for o in real):
            fails.append((str(G), cf(sig), case, outs))
    out['C3'] = dict(points=rows, cases=cases, fails=len(fails), sample=fails[:8])
    print('C3', out['C3'], flush=True)
    # (C5)
    fin = inr = inr_stay = over = over_climb = climb_cells = climb_cells_over = 0
    for G in rationals(Fr(1, 4), Fr(1, 2), Q5):
        closed, opened = split_fans(2 * G, cap=3000, maxpieces=40000)
        if opened:
            continue
        fin += 1
        info = [cell_stats(st) for _, _, st in closed]
        is_over = any(md > 0 for _, md in info)
        all_stay = all(mk <= 1 for mk, _ in info)
        if is_over:
            over += 1
            over_climb += not all_stay
        else:
            inr += 1
            inr_stay += all_stay
        for mk, md in info:
            if mk >= 2:
                climb_cells += 1
                climb_cells_over += md > 0
    out['C5'] = dict(finite=fin, in_range=inr, in_range_all_stay=inr_stay, over_step=over, over_step_with_climb=over_climb,
                     climb_cells=climb_cells, climb_cells_over_step=climb_cells_over)
    print('C5', out['C5'], flush=True)
    out['params'] = dict(Q1=Q1, Q2=Q2, Q3=Q3, Q5=Q5, seconds=round(time.time() - t0))
    json.dump(out, open('data/s983_tg_class.json', 'w'), indent=1)


if __name__ == '__main__':
    main(*[int(a) for a in sys.argv[1:]])
