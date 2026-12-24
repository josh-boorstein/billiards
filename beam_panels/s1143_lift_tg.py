"""[Deposit] TGT, Remark 9.11 (59 class points, five panels each: largest values 12.3 and 71.1). Run by run_tgt.py. Paper: TGT =
"Perpendicular beams in right triangles: above G = 1/4, every staying cell of the limit map has a closed-form region in each
panel, non-empty exactly from a threshold panel on" (in preparation).
Research name: probes/s1143_lift_tg.py, copied verbatim except the import of _setup (also in place of its research sys.path line,
if any) and this paragraph.

s1143 — queue `s1107-a`: [LIFT-IET]'s two MEASURED gaps — (G1) the panel cells `u ⊕ C(w)` ARE `T_G`'s cells at `G*`, and
(G2) `1 − min δ = 2|w| + 1` — checked against the hand proofs of general_triangles.md §s1143.

PRE-REGISTERED (written before the run; scratch data/scratch/s1143/{mindelta,percell}.py found the per-cell law on q ≤ 200, 103/103,
so (A)'s q ≤ 200 rows are NOT fresh — the fresh rows are 200 < q ≤ QMAX).
  OBJECT. K = −1 class point `G* = 1/(2ξ)`, `ξ = [1; a_1, …, a_n]` (`s1005_strip_lift.class_points(-1, ·)`), address
  `w = R^{(a_1−1)/2} ∏_{i≥2} T R^{a_i/2−1}`, `C(w)` = proper prefixes `p` with `#T(p·w_{|p|+1})` even. `T_G` cells at `G*` exact
  (`s979_limit_census.split_fans`, Fractions), each with its step word `(g_ν, δ_ν)`.
  (A) [G2, per cell] the multiset of per-cell `min δ` over `T_G`'s leg at `G*` is `{0} ∪ {−(2|p| + 2) : p ∈ C(w)}` (so the cell
      count is `|C(w)| + 1` and `1 − min δ = 2|w| + 1`), every class point `q ≤ QMAX`.
  (B) [G1] at panels `m ∈ {m0, 2m0, 4m0, 16m0, 64m0}` (`m0 = 2|w| + 1`): (B0) EVERY root `e_m` of [LIFT-IET]'s gluing equation
      `Ψ(e) = x(κ*(e))` on `(½, 1)` (grid ⊕ bisection, mpmath) — the root count is recorded; (B1) at `e_m` the panel intervals of
      the `T_G` step words (beamcorr's exact constraints, `s1012_lift_threshold.fan_cons`) tile `(0, 1)` (|gap| < 1e-30) — so the
      panel cells carry `T_G`'s words; (B2) `m²·|e_m − 2G*|` bounded (the root-convergence step); (B3) `m²·max |endpoint − T_G
      endpoint|` bounded (the constraint-convergence step, beamcorr Lemma `lem:reduction`). Bounded := the `64m0` value is within a
      factor 2 of the `16m0` value (an `α²` law), on every point.
      (B4) at `m0 − 1` some step has `m + δ < 1` (the step bound binds exactly at `m0`).
  CONTROLS that fire: (C1) the per-cell law with `−(2|p| + 1)` must miss every point; (C2) the same `T_G` words' limit-calculus
      intervals at `e* + 10⁻³` must sit `≥ 10⁻⁴` from `T_G`'s cells at `e*` (the endpoint test can fail).
  Could come out otherwise: a cell whose minimum sits below `−(2|p| + 2)` (a token with δ below the top `Z`, e.g. a `U` outer step at
  the top), a second gluing root not converging to `2G*`, or endpoint errors not `O(α²)` (a degenerate limit cell).
PRIOR ART: rulings.py --grep "min delta", "step bound" → none; grep `2h_top + 2)`, `−(2H + 2)`, `1 − min δ = 2` in general_triangles /
  cf_width_laws / claims → only §s1141's own "MEASURED identity" sentences and §s1129 (3) (the G > ½ real-m death point, another
  object); [CLASS-COUNT] (the cell count, used in the proof); [J-AFFINE]'s proof (δ_base = δ_partner − 1, used).
DATA: data_index.py --grep "min delta" / lift → data/s1141_lift_margins.json (m0 per point, not the per-cell δ) → none for the law.
RESULT: → data/s1143_lift_tg.json; general_triangles.md §s1143.
OUTCOME (s1143 run 1, ~3 min): every pre-registered item MET — (A) 280/280 (fresh q > 200: 177/177), step identity 280/280, (C1) 0 hits;
  (B) 59/59 points × 5 panels: one root per panel, tiling < 1e-30, m²|Δe| ≤ 12.3 and m²·|Δend| ≤ 71.1 levelled (64m0 ≤ 2 × 16m0),
  step bound binds exactly at m0 59/59; (C2) fires (≥ 4e-3).
Usage: probes/s1143_lift_tg.py [QMAX_A] [QMAX_B]      (defaults 400, 120)
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import resource; resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3,) * 2)
import sys, os, json
from fractions import Fraction as Fr
import _setup  # noqa: F401,E402  (deposit: replaces the research sys.path line)
import mpmath as mp
from s979_limit_census import split_fans, merge
from s1005_strip_lift import class_points, cf, from_cf
import s1012_lift_threshold as T
mp.mp.dps = 50
OUT = 'data/s1143_lift_tg.json'
EXTRA_B = [[1, 1] + [2] * 6, [1, 1, 4, 4, 4, 4], [1, 3, 4, 2, 6, 2], [1, 1, 2, 24], [1, 25, 2, 2], [1, 5, 2, 4, 2, 6]]


def addr(d):
    a = d[1:]; w = 'R' * ((a[0] - 1) // 2)
    for x in a[1:]: w += 'T' + 'R' * (x // 2 - 1)
    return w


def Cw(w): return [w[:i] for i in range(len(w)) if (w[:i] + w[i]).count('T') % 2 == 0]


def tg_cells(G):
    closed, opened = split_fans(2 * G, cap=3 * G.denominator + 40, maxpieces=40000)
    assert opened == 0, (G, opened)
    return merge(closed)          # [lo, hi, steps], increasing in s


def part_A(G):
    d = cf(1 / (2 * G)); w = addr(d); C = Cw(w); fans = tg_cells(G)
    got = sorted(min(dd for _, dd in st) for _, _, st in fans)
    pred = sorted([0] + [-(2 * len(p) + 2) for p in C]); ctrl = sorted([0] + [-(2 * len(p) + 1) for p in C])
    return dict(G=str(G), cf=d, w=w, ncell=len(fans), nC=len(C), ok=got == pred, ctrl_hit=got == ctrl,
                step_ok=1 - got[0] == 2 * len(w) + 1)


# ---- (B): [LIFT-IET]'s gluing equation, in mpmath (the s1141 construction, data/scratch/s1141/construct.py) ----
def xof(k, al): return mp.atan2(mp.sin(al), k - mp.cos(al)) / al


def psi_minus(e, m, w):
    al = mp.pi / (2 * m + e); lam = 2 * mp.cos(al); c = mp.cos; H = len(w) - 1
    ph = mp.pi / 2 - (m - 1 - H) * al
    B = c(ph) * c(al) + c(ph + al) / 2; A = lam * c(ph) * c(al) + c(ph + 2 * al) / 2 + (c(ph) if w[-1] == 'T' else 0)
    k = A / B
    for L in reversed(w[:-1]): k = (lam - 1 / k) if L == 'R' else (lam + 1 / k)
    ks = mp.sin((1 - e / 2) * al) / mp.sin(e * al / 2)
    return xof(k, al) - xof(ks, al)


def roots(m, w, N=600):
    lo, hi = mp.mpf(0.5) + mp.mpf(10) ** -20, 1 - mp.mpf(10) ** -20
    grid = [lo + (hi - lo) * i / N for i in range(N + 1)]; v = [psi_minus(x, m, w) for x in grid]; out = []
    for i in range(N):
        if v[i] == 0 or v[i] * v[i + 1] < 0:
            out.append(mp.findroot(lambda e: psi_minus(e, m, w), (grid[i], grid[i + 1]), solver='anderson'))
    return out


def panel_ivs(steps, e, a):
    out = []
    for st in steps:
        c = T.fan_cons(list(st), e, a)
        if c is None: return None
        out.append(T.interval(c))
    return out


def part_B(G):
    d = cf(1 / (2 * G)); w = addr(d); fans = tg_cells(G); m0 = 2 * len(w) + 1
    steps = [st for _, _, st in fans]; ends = [(mp.mpf(lo.numerator) / lo.denominator, mp.mpf(hi.numerator) / hi.denominator)
                                               for lo, hi, _ in fans]
    es = 2 * mp.mpf(G.numerator) / G.denominator; dmin = min(dd for st in steps for _, dd in st)
    rows = []
    for m in (m0, 2 * m0, 4 * m0, 16 * m0, 64 * m0):
        rs = roots(m, w)
        row = dict(m=m, nroots=len(rs))
        if not rs: rows.append(row); continue
        e = rs[0]; a = mp.pi / (2 * m + e); ivs = panel_ivs(steps, e, a)
        if ivs is None: row['why'] = 'cos<=0'; rows.append(row); continue
        gaps = [ivs[i][1] - ivs[i + 1][0] for i in range(len(ivs) - 1)] + [ivs[0][0], 1 - ivs[-1][1]]
        nonempty = all(iv[1] > iv[0] for iv in ivs)
        row.update(tile=bool(nonempty and max(abs(g) for g in gaps) < mp.mpf(10) ** -30),
                   worst_gap=float(max(abs(g) for g in gaps)),
                   de=[float(m * m * (r - es)) for r in rs],
                   dend=float(m * m * max(max(abs(iv[0] - E[0]), abs(iv[1] - E[1])) for iv, E in zip(ivs, ends))))
        rows.append(row)
    a0 = mp.mpf(10) ** -30; ivc = panel_ivs(steps, es + mp.mpf(10) ** -3, a0)
    ctrl = None if ivc is None else float(max(max(abs(iv[0] - E[0]), abs(iv[1] - E[1])) for iv, E in zip(ivc, ends)))
    big = [r for r in rows if 'dend' in r]
    bnd = len(big) == 5 and all(r['tile'] for r in big) and all(r['nroots'] == 1 for r in big) and \
        abs(big[-1]['de'][0]) <= 2 * abs(big[-2]['de'][0]) + 1e-12 and big[-1]['dend'] <= 2 * big[-2]['dend'] + 1e-12
    return dict(G=str(G), cf=d, w=w, m0=m0, step_bind=(m0 - 1 + dmin < 1) and (m0 + dmin >= 1), rows=rows,
                ctrl_dist=ctrl, ok=bool(bnd))


def main(qa=400, qb=120):
    ptsA = sorted(class_points(-1, qa), key=lambda g: (g.denominator, g))
    A = [part_A(G) for G in ptsA]
    fresh = [r for r in A if Fr(r['G']).denominator > 200]
    print(f"(A) per-cell law {sum(r['ok'] for r in A)}/{len(A)} (fresh q > 200: {sum(r['ok'] for r in fresh)}/{len(fresh)}); "
          f"step identity {sum(r['step_ok'] for r in A)}/{len(A)}; CONTROL (C1) -(2|p|+1) hits {sum(r['ctrl_hit'] for r in A)} (must be 0)",
          flush=True)
    ptsB = sorted(class_points(-1, qb), key=lambda g: (g.denominator, g)) + [1 / (2 * from_cf(d)) for d in EXTRA_B]
    B = []
    for G in ptsB:
        r = part_B(G); B.append(r)
        if not r['ok']: print('  (B) FAIL', r['G'], r['cf'], [(x['m'], x.get('nroots'), x.get('tile'), x.get('de'), x.get('dend')) for x in r['rows']], flush=True)
        json.dump(dict(A=A, B=B), open(OUT, 'w'), indent=0)
    print(f"(B) G1 at {len(B)} points × 5 panels: ok {sum(r['ok'] for r in B)}/{len(B)}; step bound binds exactly at m0 "
          f"{sum(r['step_bind'] for r in B)}/{len(B)}; CONTROL (C2) min dist at e*+1e-3 = {min(r['ctrl_dist'] for r in B):.2e} (must be ≥ 1e-4)")
    mx = max(max(abs(x) for x in r['rows'][-1]['de']) for r in B); md = max(r['rows'][-1]['dend'] for r in B)
    print(f"    max m²|e_m − 2G*| at 64m0: {mx:.3f};  max m²·endpoint error at 64m0: {md:.3f};  roots per panel: "
          f"{sorted(set(x['nroots'] for r in B for x in r['rows']))}")
    json.dump(dict(A=A, B=B), open(OUT, 'w'), indent=0)
    print('→', OUT)


if __name__ == '__main__':
    main(*[int(x) for x in sys.argv[1:3]])
