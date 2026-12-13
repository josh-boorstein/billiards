"""[Deposit] Remark 4.6, the numerical threshold (not part of any proof): the least m from which the partition at the true gluing root is finite with fans Sigma (named families: every panel m <= 400, and 600, 1000, 3000, 10000). Also imported by effective_M.py (glue_e: the gluing root at 50 digits). Paper: "Non-degenerate finite points of a limit map lift to irrational right triangles with finitely many perpendicular beams" (in preparation). Research name: probes/s1012_lift_threshold.py, copied verbatim except imports (deposit names), paths (data/ under irrational_beams/) and this paragraph. The census mode (the 49 class and (1/6, 1/4) points) needs research inputs not in the deposit (s1005_strip_lift.py, data/scratch/s990/lift_census.json); its record is shipped as data/lift_threshold_census.json. Run through run_all.py (family mode).

s1012 — queue `s1008-a` (EFFECTIVE Theorem L, referee R2), half 1: the TRUE lift threshold per class point.

PRE-REGISTERED. For a non-degenerate `T_G` point `G* = e*/2` with shapes `Σ` (paper 2 Def `def:nondeg`, Theorem `thm:L`), the panel-`m`
partition has exactly the fans `Σ` iff, at `α = π/(2m + e)` with `e` solving the gluing pair, every constraint of every shape is
strict on its open cell and the cells tile `(0, 1)` (Lemma `lem:chord`: also `m + δ ≥ 1`, `cos ψ > 0`). Constraints are EXACT
finite-`α` expressions (eq. `eq:recursion` with `ψ = (k₁e + k₂)α`, `k₀` even): `w = 2cot α sin(xα)`, `t = (p_ν − p_{ν−1})/(2cos(xα))`.
For each point: run `m = 1 − min δ … 400` and a few large `m`, record pass/fail; `M_true` := 1 + the last failing `m`.
  Control: `ST2` (`G* = 3/8`, `ξ = [1; 3]`) is Theorem A(ST) `j = 2`, PROVED finite for every `m ≥ 3` (paper A) — the run must
  pass at every `m ≥ 3`. A shape set that is NOT a lift must fail: perturb `e` off the gluing root (`e + 10⁻³`) ⇒ fail at large `m`.
  Could come out otherwise: `M_true` may sit far above `1 − min δ` (the asymptotic regime starts late), or pass/fail may not be
  monotone in `m` (then "threshold" is ill-posed and the row must say so).
PRIOR ART: rulings.py --grep effective / "lift threshold" / "theorem l" → nothing on this; paper 2 `thm:L` ("gives no explicit
  `M(Σ)`"), referee R2 (`audits/s1007_referee_paper2.md`); `probes/s979_lift.py` (limit check, `e₂`, κ vs measured `(G − G*)m²`
  at `m ≈ 16–80` — values, not thresholds); [TG-LIMIT-FINITE] (certified at `a₁ = 4 … 16` for `3/8`, `5/12`, `1/12`).
DATA: data_index --grep lift → `data/s979_lift.json` (limit checks, `e₂`; no per-`m` threshold) → none for thresholds.
Usage: probes/s1012_lift_threshold.py [census]
Output: data/scratch/s1012/lift_threshold.json; census → data/scratch/s1012/lift_threshold_census.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json, os, sys
import mpmath as mp
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import lift_check as L

mp.mp.dps = 40
OUT = 'data/lift_threshold.json'


def fan_cons(D, e, a):
    """exact constraints g = c_s·s + c_0 > 0 at (e, α) for step list D = [(sign, δ)]; None if cos ψ ≤ 0 somewhere."""
    k0 = k1 = k2 = 0
    ps, pc = mp.mpf(1), mp.mpf(0)                     # p = ps·s + pc
    cons = [(mp.mpf(1), mp.mpf(0), 'p0>0'), (mp.mpf(-1), mp.mpf(1), 's<1')]
    cot = mp.cot(a)
    for nu, (sg, dl) in enumerate(D, start=1):
        cons.append((sg * ps, sg * pc, 'dir%d' % nu))
        k0, k1, k2 = 1 - k0 - sg, -k1 + sg, -k2 - 2 * sg * dl
        x = k1 * e + k2
        w = 2 * cot * mp.sin(x * a); c = mp.cos(x * a)
        if c <= 0: return None
        nps, npc = -ps, -pc + w
        ts, tc = (nps - ps) / (2 * c), (npc - pc) / (2 * c)
        cons.append((-ts, 1 - tc, 't%d<1' % nu)); cons.append((ts, 1 + tc, 't%d>-1' % nu))
        ps, pc = nps, npc
    return cons


def interval(cons):
    lo, hi = mp.mpf(-10), mp.mpf(10)
    for cs, c0, _ in cons:
        if cs > 0: lo = max(lo, -c0 / cs)
        elif cs < 0: hi = min(hi, -c0 / cs)
        elif c0 <= 0: return None
    return (lo, hi)


def root_of(cons, lab):
    for cs, c0, l in cons:
        if l == lab: return -c0 / cs


def glue_e(shape, gf, l1, l2, m, e0):
    D = L.expand(shape[gf])
    def F(e):
        a = mp.pi / (2 * m + e)
        c = fan_cons(D, e, a)
        return root_of(c, l1) - root_of(c, l2)
    return mp.findroot(F, e0, tol=mp.mpf(10) ** -30)


def test_m(shape, gf, l1, l2, m, estar, e2, perturb=0):
    dmin = min(d for tok in shape for _, d in L.expand(tok))
    if m + dmin < 1: return dict(m=m, ok=False, why='step < 1')
    a0 = mp.pi / (2 * m + estar)
    try:
        e = glue_e(shape, gf, l1, l2, m, mp.mpf(estar) + e2 * a0 ** 2) + perturb
    except Exception as ex:
        return dict(m=m, ok=False, why='no gluing root: ' + str(ex)[:60])
    a = mp.pi / (2 * m + e)
    ivs = []
    for tok in shape:
        c = fan_cons(L.expand(tok), e, a)
        if c is None: return dict(m=m, ok=False, why='cos<=0')
        iv = interval(c)
        if iv is None or iv[0] >= iv[1]: return dict(m=m, ok=False, why='empty cell')
        ivs.append(iv)
    tol = mp.mpf(10) ** -25
    gaps = [ivs[i][0] - ivs[i + 1][1] for i in range(len(ivs) - 1)] + [1 - ivs[0][1], ivs[-1][0]]
    worst = max(abs(g) for g in gaps)
    ok = worst < tol
    return dict(m=m, ok=bool(ok), e=float(e), G=float(e / 2), worst_gap=float(worst),
                widths=[float(b - a_) for a_, b in ivs])


def designated(name, shape, estar):
    r = L.check(name, shape, estar)
    if not r['ok']: return None
    gf = r['glue_fan'][0]
    end = r['ends'][gf]['tight_hi'] if gf == len(shape) - 1 else r['ends'][gf]['tight_lo']
    return gf, end[0], end[1]


def main():
    rows = []
    fams = {n: (sh, e) for n, sh, e in L.FAMILIES}
    so = {r['name']: r for r in json.load(open('data/lift_check.json')).get('second_order', [])}
    for name, (shape, estar_f) in fams.items():
        estar = mp.mpf(estar_f.numerator) / estar_f.denominator
        des = designated(name, shape, estar_f)
        if des is None:
            rows.append(dict(name=name, skipped='degenerate or not ok in the limit check')); print(name, 'skipped'); continue
        gf, l1, l2 = des
        e2 = mp.mpf(eval(so[name]['e2'])) if name in so and so[name].get('e2') not in (None, 'None') else 0
        dmin = min(d for tok in shape for _, d in L.expand(tok))
        ms = list(range(max(1, 1 - dmin), 401)) + [600, 1000, 3000, 10000]
        res = [test_m(shape, gf, l1, l2, m, estar, e2) for m in ms]
        fails = [r['m'] for r in res if not r['ok']]
        Mtrue = (max(fails) + 1) if fails else ms[0]
        ctrl = [test_m(shape, gf, l1, l2, m, estar, e2, perturb=mp.mpf('1e-3'))['ok'] for m in (50, 400, 3000)]
        rows.append(dict(name=name, estar=str(estar_f), glue=(gf, l1, l2), e2=str(e2), m_first=ms[0], M_true=Mtrue,
                         fails=fails[:40], n_fail=len(fails), perturbed_pass=ctrl,
                         rows=[{k: v for k, v in r.items() if k != 'widths'} for r in res[:12]] + [r for r in res if r['m'] in (400, 10000)]))
        print(f"{name:5s} e*={str(estar_f):5s} glue={gf},{l1},{l2} first m={ms[0]} M_true={Mtrue} fails={fails[:12]} "
              f"perturbed passes={ctrl}", flush=True)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(rows, open(OUT, 'w'), indent=1, default=str)
    st2 = next(r for r in rows if r['name'] == 'ST2')
    print('CONTROL ST2 (paper A: every m >= 3):', 'PASS' if st2['M_true'] <= 3 else 'FAIL', '→', OUT)




# ---- census mode (s1012, same session): class points from the limit calculus itself, not named families ----
def census(per_K=10, Qmax=160):
    """Sample: the 25 non-degenerate (1/6, ¼) points of §s990 (data/scratch/s990/lift_census.json) ⊕ [W-CF-K] bottom-strip class
    points, scales K = −1 … 2, up to `per_K` each (smallest q first, CF lengths 1, 3, 5 interleaved). Shapes from the limit calculus
    (s990_lift_check.shape_of). Degenerate shapes are skipped (counted)."""
    from fractions import Fraction as Fr
    import random
    from lift_shapes import shape_of
    from s1005_strip_lift import class_points, cf
    pts = [('s990', Fr(r['G'])) for r in json.load(open('data/scratch/s990/lift_census.json')) if r['ok']]
    for K in (-1, 0, 1, 2):
        cps = class_points(K, Qmax)
        bylen = {}
        for g in cps: bylen.setdefault(len(cf(1 / (2 * g))), []).append(g)
        pick = []
        while len(pick) < per_K and any(bylen.values()):
            for k in sorted(bylen):
                if bylen[k] and len(pick) < per_K: pick.append(bylen[k].pop(0))
        pts += [('K%d' % K, g) for g in pick]
    rows = []
    for src, G in pts:
        opened, fans, shape = shape_of(G)
        des = designated(str(G), shape, 2 * G)
        if des is None:
            rows.append(dict(src=src, G=str(G), skipped='degenerate/not ok')); print(src, G, 'skipped', flush=True); continue
        gf, l1, l2 = des
        estar = mp.mpf(G.numerator) * 2 / G.denominator
        dmin = min(d for tok in shape for _, d in L.expand(tok))
        ms = list(range(max(1, 1 - dmin), 151)) + [300, 1000, 3000]
        res = [test_m(shape, gf, l1, l2, m, estar, 0) for m in ms]
        fails = [r['m'] for r in res if not r['ok']]
        Mtrue = (max(fails) + 1) if fails else ms[0]
        ctrl = [test_m(shape, gf, l1, l2, m, estar, 0, perturb=mp.mpf('1e-4'))['ok'] for m in (40, 1000)]
        nonmono = bool(fails) and any(r['ok'] for r in res if r['m'] < max(fails))
        rows.append(dict(src=src, G=str(G), q=G.denominator, nfans=len(shape), hits=[len(L.expand(t)) for t in shape],
                         dmin=dmin, m_first=ms[0], M_true=Mtrue, fails=fails[:30], n_fail=len(fails), nonmonotone=nonmono,
                         why=[r.get('why') for r in res if not r['ok']][:5], perturbed_pass=ctrl))
        print(f"{src:5s} G={str(G):8s} fans={len(shape)} maxhits={max(rows[-1]['hits'])} dmin={dmin} first={ms[0]} M_true={Mtrue} "
              f"nfail={len(fails)} nonmono={nonmono} ctrl={ctrl}", flush=True)
        json.dump(rows, open('data/lift_threshold_census.json', 'w'), indent=1, default=str)
    return rows


if __name__ == '__main__':
    census() if len(sys.argv) > 1 and sys.argv[1] == 'census' else main()
