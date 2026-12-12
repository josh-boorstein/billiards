"""[Deposit] Section 6 of I, the census continued, and Theorems 5.1 (gap alternation) and 5.4 (the total kink) of I checked at its 154 points:
levels mu >= 0 on every cell, every line's slope, the first graze at every junction, the gap slopes equal to the kinks, the
alternation, chi = (sum of kinks)/(q/2) odd (written K in the code), the Farey-neighbour lattice count; the per-point chi and the
number of kinked cells. Paper I: "The limit map of perpendicular beams in right triangles I: the integer atlas and the finite
points". Research name: probes/s1049_gap_alternation.py, copied verbatim except imports (deposit names), paths (data/ and figs/
under tg_limit_map/) and this paragraph. Reads data/finite_atlas_Q128.json (finite_atlas.py's output). Run through run_all.py.

s1049 — `s1021-a`: THE GAP ALTERNATION AT FINITE POINTS OF T_G, verified against its proof (§s1049).

OBJECT. The leg partition at a finite point G* (paper 2 Def `def:finite`), as sections of atlas polygons by e = e* = 2G*
(§s1021 (1)); cells, constraint forms and junction lines exactly as in probes/s1021_finite_atlas.py (imported).
Level sum U_nu := mu_1 + ... + mu_nu along a cell's itinerary, mu_nu = (-1)^(nu+1) k_{1,nu} (Prop `prop:K`).

THE PROOF BEING CHECKED (§s1049).
 (L1) mu_nu >= 0 along every leg itinerary up to closure.
 (L2) the O-cut at step nu is the line s = 2 U_nu e + 4 N_nu, the A-cut at step nu is s = (U_nu + U_{nu+1}) e + 4 N_nu + 2h
      (h in 1/2 + Z); so ordering cuts by time nu (O) < nu + 1/2 (A) < nu + 1, their slopes never decrease.
 (L3) at every junction the FIRST graze of the junction launch is a tight line of both neighbours, and every other tight
      line (either side) is strictly steeper — so min slope(Lo) = min slope(Up) = that line.
 (L4) hence gap_+(j) = kappa_{j+1}, gap_-(j) = kappa_j exactly (kappa_i = kink of cell i, equal at its two ends by
      `thm:pal`), and the gap signs alternate +, -, +, -, ... bottom to top (§s1021 (4) *Alternation*).
PRE-REGISTERED (s1049, after the proof, before this run). C1-C5 below each can fail; C5 must reproduce s1021's 154/154.
 ADDED s1049 (after the measurement Σκ/(q/2) odd 154/154, and after its proof, before this run) — [TG-KODD]:
 (C6) K := Σκ_i/(q/2) is an ODD integer; (C7) at Farey neighbours G' = p'/q' of G* (|p'q - pq'| = 1, q' >= 64q, both
      sides, two distances each) every section P_i ∩ {e = 2G'} has length in (2/q')Z_{>0} (an even number of the
      parity lemma's 1/q'-cells in s), and the complement of the sections has length EXACTLY K/q'. Could fail: a
      persisting section with an odd number of lattice cells (the pairing not in-place), or the complement not K cells
      (the linear gap picture wrong at that distance).
 Could come out otherwise: a cell with a negative level (C1); a tight line whose slope is not the (L2) value (C2 — a
 mis-read of the tag-to-step convention or of Prop K); a junction whose first graze is one-sided (C3); a gap of the
 wrong size (C4). CONTROL (K): the same test with MAX in place of MIN must fail at every defect junction — else (L3)'s
 min/max distinction is vacuous; and the slope formula with signed k_1 in place of mu must fail somewhere.
PRIOR ART: rulings.py --grep alternation / slope -> nothing on this object; general_triangles.md §s1021 (4)
 *Alternation* (the measurement, 154/154, and the equal-kink half via `thm:pal`); grep 'Σ μ' / 'M_ν' / 'μ ≥ 0' -> only
 paper A's finite-alpha M_nu (alternating sums, a different object, §s1009). No slope law for atlas lines found.
DATA: data_index.py --grep "finite point" -> none; data/s1021_finite_atlas_Q128.json (the 154 points, junction lines).
Usage: python probes/s1049_gap_alternation.py [Qmax=128] -> data/s1049_gap_alternation.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import json
import sys
from fractions import Fraction as Fr
from collections import Counter

from finite_atlas import cells_at, tight_lines


def levels(cell):
    """mu_nu, nu = 1..ell, via Prop K's signed formula (NOT abs, so C1 can fail)."""
    return [(-1) ** (nu + 1) * k1 for nu, (k1, k2) in enumerate(cell['word'], start=1)]


def level_sums(mu):
    U = [0]
    for m in mu:
        U.append(U[-1] + m)
    return U                                   # U[nu], nu = 0..ell


def predicted_slope(tag, U, signed=False):
    if tag[0] == 'box':
        return Fr(0)
    nu = tag[1] - 1                            # tag ('O', n+1) / ('A', n+1, k1n) is the cut on state p_n, n = nu
    if tag[0] == 'O':
        return Fr(2 * U[nu])
    return Fr(U[nu] + U[nu + 1])


def gtime(tag):
    """time of a cut: O at nu, A at nu + 1/2; box s>0 is the O-cut at nu = 0, box s<1 the A-cut at time -1/2."""
    if tag[0] == 'box':
        return Fr(0) if tag[1] == 0 else Fr(-1, 2)
    nu = tag[1] - 1
    return Fr(nu) if tag[0] == 'O' else Fr(2 * nu + 1, 2)


def farey_neighbours(G, mult):
    """the Farey neighbours (p0 + kp)/(q0 + kq) of G = p/q on both sides, at q' >= mult*q and >= 2*mult*q."""
    p, q = G.numerator, G.denominator
    outs = []
    for sgn in (1, -1):                          # p0*q - p*q0 = sgn
        q0 = next(x for x in range(1, q + 1) if (sgn + p * x) % q == 0)
        p0 = (sgn + p * q0) // q
        for m in (mult, 2 * mult):
            outs.append(Fr(p0 + m * p, q0 + m * q))
    return outs


def main(Qmax=128):
    src = json.load(open('data/finite_atlas_Q128.json'))
    rows = [r for r in src['rows'] if r['q'] <= Qmax]
    C = Counter()
    fails = {k: [] for k in ('C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7')}
    ctrl_max_hold_at_defect, ndefect_j, signed_bad = 0, 0, 0
    out = []
    for r in rows:
        G = Fr(r['G']); e = 2 * G
        cells, st = cells_at(G, cap=max(200, 12 * r['q']))
        assert st == 'finite'
        U = []
        for c in cells:
            mu = levels(c)
            C['cells'] += 1
            if min(mu) < 0:
                fails['C1'].append((r['G'], str(c['lo'])))
            U.append(level_sums(mu))
            Us = level_sums([(-1) ** 0 * k1 for (k1, k2) in c['word']])      # control: signed k1, wrong
            for form, tag in c['cons']:
                if tag[0] == 'box':
                    continue
                a, b, cc = form
                A = Fr(-a, b)
                C['lines'] += 1
                if A != predicted_slope(tag, U[-1]):
                    fails['C2'].append((r['G'], str(c['lo']), tag, str(A)))
                if A != predicted_slope(tag, Us):
                    signed_bad += 1
        pts = [Fr(0)] + [c['hi'] for c in cells[:-1]] + [Fr(1)]
        N = len(cells)
        # kinks: max - min slope of the tight lower lines at the bottom, of the tight upper lines at the top
        klo, khi = [], []
        for i, c in enumerate(cells):
            Tl = tight_lines(c, e, c['lo'], False); Th = tight_lines(c, e, c['hi'], True)
            klo.append(max(L[0] for L in Tl) - min(L[0] for L in Tl))
            khi.append(max(L[0] for L in Th) - min(L[0] for L in Th))
            if klo[-1] != khi[-1]:
                fails['C4'].append((r['G'], i, 'kink ends differ', str(klo[-1]), str(khi[-1])))
        kap = [Fr(0)] + klo + [Fr(0)]           # kap[i] = kink of cell i (1-indexed), box = 0
        signs = []
        for j, s in enumerate(pts):
            Lo = tight_lines(cells[j - 1], e, s, True) if j > 0 else {(Fr(0), Fr(0)): [('box', 0)]}
            Up = tight_lines(cells[j], e, s, False) if j < N else {(Fr(0), Fr(1)): [('box', 1)]}
            C['junctions'] += 1
            # (L3): first graze line (min time over both sides) shared, and the unique min slope on both sides
            def first(T):
                return min(T, key=lambda L: min(gtime(t) for t in T[L]))
            if 0 < j < N:
                fl, fu = first(Lo), first(Up)
                ok3 = (fl == fu and all(L[0] > fl[0] for L in Lo if L != fl) and all(L[0] > fu[0] for L in Up if L != fu))
            else:                               # box junctions: the box line is the min, all graze lines steeper
                box = (Fr(0), Fr(0)) if j == 0 else (Fr(0), Fr(1))
                T = Up if j == 0 else Lo
                ok3 = box in T and all(L[0] > 0 for L in T if L != box)
            if not ok3:
                fails['C3'].append((r['G'], j))
            m = min(L[0] for L in Lo)
            gp = max(L[0] for L in Up) - m                      # gap slope on side +
            gm = max(L[0] for L in Lo) - min(L[0] for L in Up)  # gap slope on side -
            if gp != kap[j + 1] or gm != kap[j]:
                fails['C4'].append((r['G'], j, str(gp), str(gm), str(kap[j + 1]), str(kap[j])))
            defect = not (len(Lo) == 1 and len(Up) == 1 and set(Lo) == set(Up))
            if defect:
                ndefect_j += 1
                if max(L[0] for L in Lo) == max(L[0] for L in Up):
                    ctrl_max_hold_at_defect += 1
            if gm > 0:
                signs.append(-1)
            if gp > 0:
                signs.append(+1)
        alt = len(signs) > 0 and signs[0] == 1 and signs[-1] == -1 and all(signs[i] == -signs[i - 1] for i in range(1, len(signs)))
        if not alt:
            fails['C5'].append((r['G'], signs))
        K = sum(klo) / Fr(r['q'], 2)
        if K.denominator != 1 or K.numerator % 2 != 1:
            fails['C6'].append((r['G'], str(K)))
        for Gp in farey_neighbours(G, 64):
            C['farey'] += 1
            ep, qp = 2 * Gp, Gp.denominator
            tot = Fr(0)
            for c in cells:
                lo = max(-(a * ep + cc) for (a, b, cc), tag in c['cons'] if b > 0)
                hi = min(a * ep + cc for (a, b, cc), tag in c['cons'] if b < 0)
                L = (hi - lo) * qp
                if not (L > 0 and L.denominator == 1 and L.numerator % 2 == 0):
                    fails['C7'].append((r['G'], str(Gp), 'section', str(L)))
                tot += hi - lo
            if (1 - tot) * qp != K:
                fails['C7'].append((r['G'], str(Gp), 'complement', str((1 - tot) * qp), str(K)))
        out.append(dict(G=r['G'], K=str(K), signs=signs, nkinked=sum(1 for k in klo if k > 0), kinks=[str(k) for k in klo]))
    summ = dict(Qmax=Qmax, points=len(rows), **C, fails={k: len(v) for k, v in fails.items()},
                fail_examples={k: v[:5] for k, v in fails.items() if v},
                control_K_max_holds_at_defect=f'{ctrl_max_hold_at_defect}/{ndefect_j}',
                control_signed_slope_mismatches=signed_bad,
                kinked_cells_hist=dict(Counter(x['nkinked'] for x in out)))
    ok = all(not v for v in fails.values()) and ctrl_max_hold_at_defect < ndefect_j and signed_bad > 0
    summ['ALL_OK'] = ok
    json.dump(dict(summary=summ, rows=out), open('data/gap_alternation.json', 'w'), indent=0, default=str)
    print(json.dumps(summ, indent=1, default=str))


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 128)
