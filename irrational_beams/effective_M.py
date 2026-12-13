"""[Deposit] Proposition 4.5 and Remark 4.6 (Appendix A, Effective thresholds; Appendix B, the proof): M_eff at the 59 non-degenerate points, (a)-(d) in rational arithmetic (condition (d), the hits before the last non-perpendicular, added in v1.10 from the research keeper's s1113 revision), the omitted-constraint assertion, and the control (the remainder bounds against the exact values at 50 digits in panels M_eff, M_eff + 4, ..., M_eff + 40 and m = 1000). Paper: "Non-degenerate finite points of a limit map lift to irrational right triangles with finitely many perpendicular beams" (in preparation). Research name: probes/s1012_effective_M.py, copied verbatim except imports (deposit names), paths (data/ under irrational_beams/) and this paragraph. The point list and the numerical thresholds M_true are read from data/lift_threshold.json and data/lift_threshold_census.json (lift_threshold.py's records). Run through run_all.py: all 59 points with --full; the default run does a sample through effective_M_sample.py, which calls the functions below.

s1012 — queue `s1008-a`, half 2: an EFFECTIVE Theorem L. For a non-degenerate point with shapes `Σ`, an explicit `M_eff(Σ)` such
that the lift is finite with fans `Σ` at every panel `m ≥ M_eff`, from rigorous α⁴ remainder bounds; compared with `M_true`
(probes/s1012_lift_threshold.py) and the second-order prediction (§s1012b).

PRE-REGISTERED.
  Cleared form: every constraint (s > 0, s < 1, dir_ν: g_ν p_{ν−1} > 0, 2C_ν ∓ (p_ν − p_{ν−1}) > 0), every cell end s_end = −b/a
  (a ∈ {±1, ±2} constant) and the gluing difference γ = s_{l1} − s_{l2} are EXACT integer combinations of s, 1, W(x, α) =
  2cot α sin(xα), C(x, α) = cos(xα), x = k₁e + k₂. Expansion W = 2x − (2x/3 + x³/3)α² + R_W, C = 1 − x²α²/2 + R_C with, for |xα| <
  π/2, α ≤ π/2:
     |R_W| ≤ 2|x|(x²/18 + x⁴/120 + 1/(45(1 − α²/9)))α⁴    (sin y/y alternating; α cot α = 1 − Σ_{n≥1} 2ζ(2n)(α/π)^{2n}, ζ(2n) ≤ ζ(4))
     |R_C| ≤ x⁴α⁴/24.
  For |e − e*| ≤ r: IVT on e ↦ γ(e, π/(2m + e)) gives a root with |e − e*| ≤ ρ = α₊²(Γ₁ + α₊²B_γ)/|γ′| ≤ r and |e − e* − e₂α²| ≤
  E₄α⁴; every end value v = η + cα² + R with |R| ≤ D_vα⁴ (c = v₁(e*) + v₀′e₂). Conditions at α₊ = π̄/(2m + e* − r) (π̄ = 22/7):
  m ≥ 1 − min δ; α₊ ≤ 3/(2X) (⇒ cos ψ > 0, |xα| < π/2); ρ ≤ r; η + cu − D_vu² > 0 at u = α₊² for every end constraint that is not
  the end's binding one or the gluing partner (η = 0 ⇒ (H5): c > 0 needed). All monotone in α ⇒ every m ≥ M_eff passes.
  Checks that can fail: (i) e₂ from γ₀, γ₁ equals s979_lift.second_order's (ST2: 45/128); (ii) the bound |v − η − cα²| ≤ D_vα⁴
  holds against the EXACT values (mpmath, real gluing root) at m = M_eff, M_eff + 4, …, M_eff + 40 and at m = 10³ — a violated bound
  means a wrong remainder; (iii) M_eff ≥ M_true at every point (else the bound is unsound); (iv) no end constraint with η = 0,
  c ≤ 0 that is not identically zero (else the point violates (H5) and the limit check was wrong).
PRIOR ART: §s1012b (M_true, second-order predictor, 47/49); paper 2 `thm:L`'s proof (implicit function theorem, no constants);
  referee R2; rulings.py --grep effective / "lift threshold" → none.
DATA: data/scratch/s1012/lift_threshold{,_census}.json (M_true); data_index → nothing else.
Output: data/scratch/s1012/effective_M.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json, os, sys
from fractions import Fraction as Fr
from collections import defaultdict
import mpmath as mp
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import lift_check as L

PIBAR = Fr(22, 7)                       # > π
OUT = 'data/effective_M.json'


class Comb:
    """Σ coeff·term, terms: 's', '1', ('W', k1, k2), ('C', k1, k2). Exact rational coefficients."""
    def __init__(self, d=None): self.d = defaultdict(Fr, d or {})
    def __add__(self, o):
        r = Comb(self.d)
        for k, v in o.d.items(): r.d[k] += v
        return r.clean()
    def __neg__(self): return Comb({k: -v for k, v in self.d.items()})
    def __sub__(self, o): return self + (-o)
    def sc(self, c): return Comb({k: c * v for k, v in self.d.items()}).clean()
    def clean(self):
        self.d = defaultdict(Fr, {k: v for k, v in self.d.items() if v != 0}); return self
    def zero(self): return not self.d
    def a(self): return self.d.get('s', Fr(0))
    def b(self): return Comb({k: v for k, v in self.d.items() if k != 's'})


def W(k1, k2): return Comb({('W', k1, k2): 1})
def C(k1, k2): return Comb({('C', k1, k2): 1})
ONE, S = Comb({'1': 1}), Comb({'s': 1})


def fan(D):
    k0 = k1 = k2 = 0
    p = S
    cons = {'p0>0': S, 's<1': ONE - S}
    for nu, (sg, dl) in enumerate(D, start=1):
        cons['dir%d' % nu] = p.sc(sg)
        k0, k1, k2 = 1 - k0 - sg, -k1 + sg, -k2 - 2 * sg * dl
        assert k0 % 2 == 0
        pn = -p + W(k1, k2)
        dp = pn - p
        cons['t%d<1' % nu] = C(k1, k2).sc(2) - dp
        cons['t%d>-1' % nu] = C(k1, k2).sc(2) + dp
        p = pn
    return cons


def root(c):
    """s_end = −b/a as a Comb without s."""
    a = c.a(); assert a != 0
    return c.b().sc(Fr(-1) / a)


def at(c, send):
    """value of constraint c at s = send (Comb without s)."""
    return c.b() + send.sc(c.a())


# ---- expansion data of a Comb (no 's' term) at e*, with bounds over |e − e*| ≤ r ----
def expand(c, estar, r, a0):
    """returns dict: v0 (at e*), v0p (slope in e), v1 (at e*), L1 (Lipschitz of v1 in e), B (α⁴ remainder bound), Xmax."""
    v0 = v0p = v1 = Fr(0); L1 = B = Fr(0); X = Fr(0)
    for k, co in c.d.items():
        if k == '1': v0 += co; continue
        typ, k1, k2 = k
        x = k1 * estar + k2
        xm = abs(x) + abs(k1) * r
        X = max(X, xm)
        if typ == 'W':
            v0 += co * 2 * x; v0p += co * 2 * k1
            v1 += co * -(Fr(2, 3) * x + x ** 3 / 3)
            L1 += abs(co) * abs(k1) * (Fr(2, 3) + xm ** 2)
            B += abs(co) * 2 * xm * (xm ** 2 / 18 + xm ** 4 / 120 + 1 / (45 * (1 - a0 ** 2 / 9)))
        else:
            v0 += co; v1 += co * -(x ** 2) / 2
            L1 += abs(co) * abs(k1) * xm
            B += abs(co) * xm ** 4 / 24
    return dict(v0=v0, v0p=v0p, v1=v1, L1=L1, B=B, X=X)


def setup(shape, estar):
    """per fan: constraints; per end: binding Comb, excluded labels; gluing pair. Uses the exact LIMIT check (s979_lift.check)."""
    r = L.check('x', shape, estar)
    assert r['ok'], 'not non-degenerate'
    fans = [fan(L.expand(t)) for t in shape]
    gf = r['glue_fan'][0]
    ends = []
    for i, en in enumerate(r['ends']):
        for side in ('lo', 'hi'):
            labs = en['tight_' + side]
            sv = Fr(en[side])
            if (side == 'lo' and sv == 0) or (side == 'hi' and sv == 1):
                bind = None; send = Comb() if sv == 0 else ONE
            else:
                bind = labs[0]; send = root(fans[i][bind])
            ends.append(dict(fan=i, side=side, s0=sv, labs=labs, bind=bind, send=send))
    gend = ends[2 * gf + (1 if gf == len(shape) - 1 else 0)]
    l1, l2 = gend['labs'][:2]
    gamma = root(fans[gf][l1]) - root(fans[gf][l2])
    # audit s1012 row 24 repair: the excluded labels (α = 0 tight, deduped) must be EXACTLY the identity-tight ones —
    # one label at every non-gluing end; at the gluing cell's inner end the designated pair, at its far end their lem:reversal images
    for en in ends:
        if en['fan'] != gf: assert len(en['labs']) == 1, ('non-gluing end with', en['labs'])
    assert set(gend['labs']) == {l1, l2}, ('gluing end', gend['labs'])
    n = len(L.expand(shape[gf]))
    far = [en for en in ends if en['fan'] == gf and en is not gend][0]
    ims = [rev_image(l, n) for l in (l1, l2)]
    F = fans[gf]
    for lab in far['labs']:
        assert any(i is not None and (lab == i or same_constraint(F[lab], F[i])) for i in ims), ('far-end label not a reversal image', lab, ims)
    return fans, ends, gf, (l1, l2), gamma, r


def rev_image(lab, n):
    """lem:reversal on a palindromic shape of n hits: p_k <-> p_{n-1-k}, t_ν <-> −t_{n−ν}; launch s ↔ closing hit."""
    import re
    if lab == 'p0>0': return 'dir%d' % n
    if lab == 's<1': return 't%d>-1' % n
    mm = re.fullmatch(r'dir(\d+)', lab)
    if mm: return 'dir%d' % (n - int(mm.group(1)) + 1)
    mm = re.fullmatch(r't(\d+)(<1|>-1)', lab)
    nu = int(mm.group(1))
    if nu == n: return 's<1' if mm.group(2) == '>-1' else None
    return 't%d%s' % (n - nu, '>-1' if mm.group(2) == '<1' else '<1')


def same_constraint(c1, c2):
    """c2 = λ·c1 with λ > 0 identically (as combinations, i.e. at every (e, α))."""
    k = next(iter(c1.d))
    if k not in c2.d: return False
    lam = c2.d[k] / c1.d[k]
    return lam > 0 and (c1.sc(lam) - c2).zero()


def effective(shape, estar, r, mmin, Mcap=10 ** 6):
    fans, ends, gf, (l1, l2), gamma, chk = setup(shape, estar)
    # gluing curve data
    def bounds_at(a0):
        g = expand(gamma, estar, r, a0)
        return g
    g = bounds_at(Fr(1))
    gp = g['v0p']; assert g['v0'] == 0 and gp != 0, (g['v0'], gp)
    e2 = -g['v1'] / gp
    # every end value to check
    checks = []
    for en in ends:
        for lab, c in fans[en['fan']].items():
            if lab == en['bind'] or lab in en['labs']: continue      # binding, or tight by (H3)/gluing/reversal (deduped labels)
            v = at(c, en['send'])
            if v.zero(): continue
            checks.append((en['fan'], en['side'], lab, v, lab in en['labs']))
    X = max(expand(v, estar, r, Fr(1))['X'] for *_, v, _ in checks)
    X = max(X, g['X'])
    for f in fans:                                                    # every hit's x (cos ψ > 0 at every hit, not only checked ones)
        for c in f.values():
            X = max(X, expand(c.b(), estar, r, Fr(1))['X'])

    # s1113 (beamcorr audit item 3): condition (d) h|k1| < |x(e*)| at every hit before the last (x(e*) != 0 by lem:noperp)
    inter = []
    for t in shape:
        k1 = k2 = 0; st = L.expand(t)
        for i, (g_, d_) in enumerate(st, 1):
            k1, k2 = -k1 + g_, -k2 - 2 * g_ * d_
            if i < len(st):
                assert k1 * estar + k2 != 0, 'lem:noperp violated'
                if k1: inter.append((abs(k1), abs(k1 * estar + k2)))

    def ok_at(m):
        a = PIBAR / (2 * m + estar - r)
        if a > Fr(3, 2) / X: return False, 'cos'
        u = a * a
        gg = expand(gamma, estar, r, a)
        G1 = abs(gg['v1']) + gg['L1'] * r
        rho = u * (G1 + u * gg['B']) / abs(gp)
        if rho > r: return False, 'rho'
        if any(rho * a1 >= ax for a1, ax in inter): return False, 'd'
        E4 = (gg['L1'] * (G1 + u * gg['B']) / abs(gp) + gg['B']) / abs(gp)
        worst = None
        for fi, side, lab, v, tight0 in checks:
            ex = expand(v, estar, r, a)
            eta = ex['v0']; c = ex['v1'] + ex['v0p'] * e2
            D = abs(ex['v0p']) * E4 + ex['L1'] * (G1 + u * gg['B']) / abs(gp) + ex['B']
            if eta < 0: return False, 'eta<0 %s' % lab
            if eta == 0 and c <= 0: return False, 'H5 fails %s' % lab
            f = eta + c * u - D * u * u
            if f <= 0: return False, 'end %d %s %s' % (fi, side, lab)
        return True, None
    m = mmin
    while not ok_at(m)[0]:
        m = m + 1 if m < 200 else int(m * 1.05) + 1
        if m > Mcap: return None
    # exact minimal M by bisection when we jumped
    lo = max(mmin, m // 2)
    while lo < m and ok_at(lo)[0]: lo -= 1
    hi = m
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok_at(mid)[0]: hi = mid
        else: lo = mid
    M = hi if not ok_at(lo)[0] else lo
    # second-order data per check (for reporting)
    so = []
    for fi, side, lab, v, tight0 in checks:
        ex = expand(v, estar, r, Fr(1))
        so.append((fi, side, lab, float(ex['v0']), float(ex['v1'] + ex['v0p'] * e2)))
    return dict(M_eff=M, why_below=ok_at(M - 1)[1] if M > mmin else None, e2=e2, X=float(X), checks=len(checks), so=so,
                gf=gf, glue=(l1, l2), gamma_slope=gp)


# ---------- validation (ii): exact values vs the bound ----------
def numeric_check(shape, estar, r, ms):
    import lift_threshold as T
    mp.mp.dps = 50
    fans, ends, gf, (l1, l2), gamma, chk = setup(shape, estar)
    g = expand(gamma, estar, r, Fr(1)); gp = g['v0p']; e2 = -g['v1'] / gp
    def ev(c, e, a):
        tot = mp.mpf(0)
        for k, co in c.d.items():
            if k == '1': tot += mp.mpf(co.numerator) / co.denominator; continue
            typ, k1, k2 = k; x = k1 * e + k2
            tot += (mp.mpf(co.numerator) / co.denominator) * (2 * mp.cot(a) * mp.sin(x * a) if typ == 'W' else mp.cos(x * a))
        return tot
    worst = 0.0
    es = mp.mpf(estar.numerator) / estar.denominator
    for m in ms:
        e = T.glue_e(shape, gf, l1, l2, m, es)
        a = mp.pi / (2 * m + e); af = Fr(mp.nstr(a, 30))
        u = a * a
        gg = expand(gamma, estar, r, af)
        G1 = abs(gg['v1']) + gg['L1'] * r
        E4 = (gg['L1'] * (G1 + af * af * gg['B']) / abs(gp) + gg['B']) / abs(gp)
        # gluing-curve check: |e − e* − e2 α²| ≤ E4 α⁴
        lhs = abs(e - es - (mp.mpf(e2.numerator) / e2.denominator) * u)
        worst = max(worst, float(lhs / (mp.mpf(E4.numerator) / E4.denominator * u * u)))
        for en in ends:
            for lab, c in fans[en['fan']].items():
                if lab == en['bind'] or lab in en['labs']: continue
                v = at(c, en['send'])
                if v.zero(): continue
                ex = expand(v, estar, r, af)
                eta = ex['v0']; cc = ex['v1'] + ex['v0p'] * e2
                D = abs(ex['v0p']) * E4 + ex['L1'] * (G1 + af * af * gg['B']) / abs(gp) + ex['B']
                val = ev(v, e, a)
                pred = mp.mpf(eta.numerator) / eta.denominator + mp.mpf(cc.numerator) / cc.denominator * u
                if D == 0:
                    assert abs(val - pred) < mp.mpf(10) ** -40, (lab, val, pred); continue
                ratio = abs(val - pred) / (mp.mpf(D.numerator) / D.denominator * u * u)
                worst = max(worst, float(ratio))
    return worst          # must be ≤ 1


def points():
    from lift_shapes import shape_of
    fam = [(n, sh, e) for n, sh, e in L.FAMILIES if L.check(n, sh, e)['ok']]
    out = [('fam', n, sh, Fr(e)) for n, sh, e in fam]
    for r in json.load(open('data/lift_threshold_census.json')):
        if 'skipped' in r: continue
        G = Fr(r['G']); out.append((r['src'], r['G'], shape_of(G)[2], 2 * G))
    return out


def main():
    Mt = {r['name']: r['M_true'] for r in json.load(open('data/lift_threshold.json')) if 'M_true' in r}
    Mt.update({r['G']: r['M_true'] for r in json.load(open('data/lift_threshold_census.json')) if 'M_true' in r})
    so_ref = {r['name']: r.get('e2') for r in json.load(open('data/lift_check.json')).get('second_order', [])}
    rows = []
    for src, name, shape, estar in points():
        mmin = max(1, 1 - min(d for t in shape for _, d in L.expand(t)))
        best = None
        for r in (Fr(1, 2), Fr(1, 4), Fr(1, 8), Fr(1, 16), Fr(1, 32), Fr(1, 64)):
            r = min(r, estar / 2, (2 - estar) / 2)
            res = effective(shape, estar, r, mmin)
            if res and (best is None or res['M_eff'] < best[1]['M_eff']): best = (r, res)
        r, res = best
        e2ok = (str(res['e2']) == so_ref[name]) if name in so_ref and so_ref[name] not in (None, 'None') else None
        bound = numeric_check(shape, estar, r, list(range(res['M_eff'], res['M_eff'] + 41, 4)) + [1000])
        row = dict(src=src, name=name, estar=str(estar), mmin=mmin, M_true=Mt.get(name), M_eff=res['M_eff'], r=str(r),
                   ratio=(res['M_eff'] / Mt[name]) if Mt.get(name) else None, binding=res['why_below'], e2=str(res['e2']),
                   e2_matches_s979=e2ok, X=res['X'], bound_worst_ratio=bound, sound=(Mt.get(name) is None or res['M_eff'] >= Mt[name]))
        rows.append(row)
        print(f"{src:5s} {name:8s} mmin={mmin:3d} M_true={Mt.get(name)} M_eff={res['M_eff']:6d} ratio={row['ratio'] and round(row['ratio'], 1)} "
              f"r={r} bind={res['why_below']} e2ok={e2ok} bound≤{bound:.3f}", flush=True)
        os.makedirs(os.path.dirname(OUT), exist_ok=True)
        json.dump(rows, open(OUT, 'w'), indent=1, default=str)
    print('sound', sum(r['sound'] for r in rows), '/', len(rows), '; bound respected', sum(r['bound_worst_ratio'] <= 1 for r in rows),
          '/', len(rows), '; e2 matches', sum(1 for r in rows if r['e2_matches_s979']), 'of', sum(1 for r in rows if r['e2_matches_s979'] is not None))


if __name__ == '__main__':
    main()
