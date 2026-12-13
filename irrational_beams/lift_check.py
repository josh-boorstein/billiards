"""[Deposit] Theorem 4.4 at small denominators (Appendix A): the limit calculus at the twelve finite points of T_G with denominator <= 24, in exact rational arithmetic -- cells, tiling, tight constraints, (H1)-(H3), strict (H5), gamma'(e*) -- and the second-order coefficient e_2 (and kappa) of each, with the slack coefficients of the third tight constraint at 3/16 (N3) and 1/16 (Z). Family names: ST1 = (F) J = 1 (G* = 1/4), F2 = (F) J = 2 (1/12), F3 = (F) J = 3 (1/24), ST2..ST6 = (ST) j = 2..6 (3/8 ... 11/24), WF-2 = 5/24, N3 = 3/16, Y = 7/24, Z = 1/16 (G* = e*/2). Paper: "Non-degenerate finite points of a limit map lift to irrational right triangles with finitely many perpendicular beams" (in preparation). Research name: probes/s979_lift.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under irrational_beams/) and this paragraph. Run through run_all.py (or alone: python lift_check.py).

s979 — the LIMIT fan calculus (α → 0 at fixed e := ε/α = 2G) in EXACT rational arithmetic, and the hypotheses of the LIFT THEOREM
(§s979 (4)): a fan-stack shape whose α → 0 limit tiles (0, 1) NON-DEGENERATELY at e* (every fan end bound by exactly one constraint,
except the one A–O junction and its reversal image at s = 0, bound by two; internal junctions are shared vertices of a common prefix;
the A–O mismatch g(e) has g(e*) = 0, g′(e*) ≠ 0) is finite for every large m, at e(m) = e* + O(α²).

THE LIMIT. A step ±(m + δ) has 2Δα = ±(π − ε + 2δα), so every incidence angle is ψ = k₀π + k₁ε + k₂α with integers, by
ψ_ν = π − ψ_{ν−1} − 2Δ_να; as α → 0 at fixed e: cos ψ → (−1)^{k₀}, 2 cot α sin ψ → 2(−1)^{k₀}(k₁e + k₂). Moments p_ν = −p_{ν−1} + w_ν and offsets
t_ν = (p_ν − p_{ν−1})/2 (k₀ even required) are AFFINE in (s, e) with integer coefficients; at finite α every constraint is the same
expression with analytic corrections in α (2cot α sin(k₁ε + k₂α) and cos(k₁ε + k₂α) at ε = eα), uniformly on compacts.
PRE-REGISTERED (s979, before this run): (L1) for ST j = 2 … 6 (e* = 1 − 1/(2j)), WF(·, 4) (e* = ½), F(m, 3) (e* = 1/12) the hypotheses hold
(sanity — those families are PROVED for all m); (L2) for WF⁻₂ (e* = 5/12), N₃ (3/8), Y (7/12), Z (1/8), WF⁻₄ (½) they hold; (L3) control:
for the 0.2322 hybrid (finite at m = 4 only) and N₄, N₅ the hypotheses FAIL (no tiling at any e, or a degenerate end). Could come out
otherwise: a family finite at every m tested could still have a degenerate limit (two constraints tight at an internal end at e*) —
then the lift needs a second-order argument and the theorem does not apply.
PRIOR ART: [TG-BRIDGE] (finite-a₁ fan IET → T_G, cell persistence for WIDE cells, no finiteness transfer: "identities AMONG cells do not
transfer"); [TG-LIMIT-FINITE] (MEASURED); §s979 (2)–(3). The theorem here transfers exactly one identity — the A–O gluing — by the
implicit function theorem, and the others are shared vertices, identities at every α.
DATA: data/s979_fan_families.json (the float/certified family rows).
Usage: python probes/s979_lift.py → data/s979_lift.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
from fractions import Fraction as Fr

OUT = 'data/lift_check.json'


def expand(tok, m='m'):
    """tokens like 'm', 'm-1', '-m-1', '-m-2^4' → list of (sign, δ): step = sign·(m + δ)."""
    out = []
    for t in tok.split():
        rep = 1
        if '^' in t: t, rep = t.split('^'); rep = int(rep)
        sg = -1 if t.startswith('-') else 1
        t = t.lstrip('-')
        out += [(sg, int(t[1:]) if len(t) > 1 else 0)] * rep
    return out


class Aff:
    """a_s·s + a_e·e + a_0 with rational coefficients."""
    def __init__(self, s=0, e=0, c=0): self.s, self.e, self.c = Fr(s), Fr(e), Fr(c)
    def __add__(self, o): return Aff(self.s + o.s, self.e + o.e, self.c + o.c)
    def __sub__(self, o): return Aff(self.s - o.s, self.e - o.e, self.c - o.c)
    def __neg__(self): return Aff(-self.s, -self.e, -self.c)
    def scale(self, k): return Aff(self.s * k, self.e * k, self.c * k)
    def at(self, s, e): return self.s * s + self.e * e + self.c
    def __repr__(self): return '(%s·s %+s·e %+s)' % (self.s, self.e, self.c)


def limit_fan(D):
    """D = list of (sign, δ). Returns constraints [(Aff g, label)] meaning g > 0, and the hit data."""
    k0, k1, k2 = 0, 0, 0
    p = Aff(s=1)
    cons = [(Aff(s=1), 'p0>0'), (Aff(s=-1, c=1), 's<1')]
    hits = []
    for nu, (sg, dl) in enumerate(D, start=1):
        cons.append((p.scale(sg), 'dir%d' % nu))                    # sgn p_{ν−1} = sgn Δ_ν
        k0, k1, k2 = 1 - k0 - sg, -k1 + sg, -k2 - 2 * sg * dl
        if k0 % 2: return None, 'cos<0 at hit %d' % nu
        w = Aff(e=2 * k1, c=2 * k2)
        pn = -p + w
        t = (pn - p).scale(Fr(1, 2))
        cons.append((Aff(c=1) - t, 't%d<1' % nu)); cons.append((Aff(c=1) + t, 't%d>-1' % nu))
        hits.append(dict(nu=nu, k=(k0 % 2, k1, k2), t=t))
        p = pn
    if not (k1 == 0 and k2 == 0): return None, 'not head-on'
    return cons, hits


def interval(cons, e):
    lo, hi = Fr(-10), Fr(10)
    for g, lab in cons:
        a, b = g.s, g.e * e + g.c
        if a > 0: lo = max(lo, -b / a)
        elif a < 0: hi = min(hi, -b / a)
        elif b <= 0: return None
    return (lo, hi) if lo < hi else None


def tight(cons, s, e):
    """labels of the constraints tight at (s, e), DEDUPED: constraints that are the same affine function up to a positive factor
    (p0>0 ≡ dir1, the O-graze dir_n ≡ the head-on p_{n−1}, …) count once — the representative is the first label."""
    out, seen = [], []
    for g, lab in cons:
        if g.at(s, e) != 0: continue
        key = None
        for k in (g.s, g.e, g.c):
            if k != 0: key = (g.s / abs(k), g.e / abs(k), g.c / abs(k)); break
        if key in seen: continue
        seen.append(key); out.append(lab)
    return out


def hitno(lab):
    import re
    return int(re.findall(r'\d+', lab)[0]) if re.findall(r'\d+', lab) else 0


def check(name, shape, estar):
    """shape top → bottom. Non-degenerate pattern: ONE gluing fan has two distinct tight constraints at each end (the A–O junction and
    its reversal image), every other fan end exactly one; internal junctions are grazes at the SAME hit of a COMMON prefix."""
    e = Fr(estar)
    fans = []
    for tok in shape:
        cons, hits = limit_fan(expand(tok))
        if cons is None: return dict(name=name, ok=False, why=hits)
        fans.append((tok, cons, hits))
    ivs = [interval(c, e) for _, c, _ in fans]
    if any(iv is None for iv in ivs): return dict(name=name, ok=False, why='empty fan at e*')
    tiles = ivs[0][1] == 1 and ivs[-1][0] == 0 and all(ivs[i][0] == ivs[i + 1][1] for i in range(len(ivs) - 1))
    if not tiles: return dict(name=name, ok=False, why='no tiling at e*', ivs=[(str(a), str(b)) for a, b in ivs])
    ends = []
    for i, ((tok, c, _), (lo, hi)) in enumerate(zip(fans, ivs)):
        ends.append(dict(fan=i, lo=str(lo), hi=str(hi), tight_lo=tight(c, lo, e), tight_hi=tight(c, hi, e)))
    counts = [(len(x['tight_lo']), len(x['tight_hi'])) for x in ends]
    glue = [i for i, c2 in enumerate(counts) if c2 == (2, 2)]
    degenerate = [dict(fan=i, lo=ends[i]['tight_lo'], hi=ends[i]['tight_hi']) for i, c2 in enumerate(counts)
                  if c2 not in ((1, 1), (2, 2)) or (c2 == (2, 2) and len(glue) > 1)]
    pat = len(glue) == 1 and not degenerate
    shared = True                                                    # (H3), audit G25: a real test
    for i in range(len(fans) - 1):
        a = expand(fans[i][0]); b = expand(fans[i + 1][0])
        la = [l for l in ends[i]['tight_lo'] if l not in ('s<1', 'p0>0')]
        lb = [l for l in ends[i + 1]['tight_hi'] if l not in ('s<1', 'p0>0')]
        pairs = [(x, y) for x in la for y in lb if hitno(x) == hitno(y) and x[0] == y[0] and hitno(x) >= 1]   # the gluing fan has 2 tight
        if len(pairs) != 1: shared = False; continue
        x, y = pairs[0]
        nu = hitno(x)
        common = a[:nu - 1] == b[:nu - 1]
        if x.startswith('t'):                                    # A-type junction: adjacent sides at hit ν (common vertex)
            adj = nu <= len(a) and nu <= len(b) and a[nu - 1][0] == b[nu - 1][0] and abs(a[nu - 1][1] - b[nu - 1][1]) == 1
        else:                                                        # O-type junction (dir): the moment p_{ν−1} vanishes on the common prefix
            adj = True
        shared &= common and adj
    gprime = None
    if len(glue) == 1:
        tok, c, _ = fans[glue[0]]
        end = ends[glue[0]]
        labs = [l for l in (end['tight_hi'] if ivs[glue[0]][1] != 1 or glue[0] == len(fans) - 1 else end['tight_lo']) if l != 's<1' and l != 'p0>0']
        labs = end['tight_hi'] if glue[0] == len(fans) - 1 else end['tight_lo']
        roots = [(lab, -g.e / g.s) for g, lab in c if lab in labs and g.s != 0]
        if len(roots) >= 2: gprime = roots[0][1] - roots[1][1]
    ok = tiles and pat and gprime not in (None, 0) and shared
    return dict(name=name, ok=bool(ok), estar=str(e), tiles=tiles, pattern=pat, glue_fan=glue, gprime=str(gprime), shared=shared,
                degenerate=degenerate, ends=ends)


FAMILIES = [
    ('ST1', ["m m"], Fr(1, 2)),
    ('F2', ["m -m -m m", "m m"], Fr(1, 6)),
    ('ST2', ["m m", "m m-1 m-2^2 m-1 m"], Fr(3, 4)),
    ('ST3', ["m m", "m m-1 m-2^2 m-1 m", "m m-1 m-2 m-3 m-4^2 m-3 m-2 m-1 m"], Fr(5, 6)),
    ('ST4', ["m m", "m m-1 m-2^2 m-1 m", "m m-1 m-2 m-3 m-4^2 m-3 m-2 m-1 m", "m m-1 m-2 m-3 m-4 m-5 m-6^2 m-5 m-4 m-3 m-2 m-1 m"], Fr(7, 8)),
    ('ST5', ["m m"] + [' '.join('m' if c == 0 else 'm-%d' % c for c in list(range(2 * i - 1)) + [2 * i - 2] + list(range(2 * i - 3, -1, -1))) for i in range(2, 6)], Fr(9, 10)),
    ('ST6', ["m m"] + [' '.join('m' if c == 0 else 'm-%d' % c for c in list(range(2 * i - 1)) + [2 * i - 2] + list(range(2 * i - 3, -1, -1))) for i in range(2, 7)], Fr(11, 12)),
    ('WF4', ["m m", "m m-1 m-2^4 m-1 m"], Fr(1, 2)),
    ('F3', ["m -m m m -m m", "m -m -m m", "m m"], Fr(1, 12)),
    ('WF-2', ["m -m -m-1^2 -m m", "m m"], Fr(5, 12)),
    ('WF-4', ["m -m -m-1^4 -m m", "m m"], Fr(1, 2)),
    ('N3', ["m -m -m-1 -m-2 -m-3^2 -m-2 -m-1 -m m", "m m"], Fr(3, 8)),
    ('Y', ["m m", "m m-1 m-2^3 m-3 m-4^2 m-3 m-2^3 m-1 m"], Fr(7, 12)),
    ('Z', ["m -m m m -m-1 -m-2^4 -m-1 m m -m m", "m -m -m m", "m m"], Fr(1, 8)),
]
CONTROLS = [
    ('hybrid', ["m m", "m m-1 m-2^3 m-3^2 m-2^3 m-1 m", "m m-1 m-2^3 m-3^2 m-2^2 m-3^2 m-2^3 m-1 m"]),
    ('N4', ["m -m -m-1 -m-2 -m-3 -m-4^2 -m-3 -m-2 -m-1 -m m", "m m"]),
    ('N5', ["m -m -m-1 -m-2 -m-3 -m-4 -m-5^2 -m-4 -m-3 -m-2 -m-1 -m m", "m m"]),
]


def scan_e(shape):
    """EXACT (audit G34): a tiling at an isolated e is a crossing of two constraint root lines s = u·e + v (or of one with s = 0, 1);
    test every crossing in (0, 2) and every midpoint between consecutive crossings. Returns the tiling e's (as strings)."""
    fans = [limit_fan(expand(t))[0] for t in shape]
    if any(f is None for f in fans): return []
    lines = {(Fr(0), Fr(0)), (Fr(0), Fr(1))}
    for c in fans:
        for g, lab in c:
            if g.s != 0: lines.add((-g.e / g.s, -g.c / g.s))
    lines = sorted(lines)
    cand = sorted({(v2 - v1) / (u1 - u2) for i, (u1, v1) in enumerate(lines) for (u2, v2) in lines[i + 1:]
                   if u1 != u2 and 0 < (v2 - v1) / (u1 - u2) < 2})
    pts = cand + [(cand[i] + cand[i + 1]) / 2 for i in range(len(cand) - 1)]
    hits = []
    for e in pts:
        ivs = [interval(c, e) for c in fans]
        if any(iv is None for iv in ivs): continue
        if ivs[0][1] == 1 and ivs[-1][0] == 0 and all(ivs[i][0] == ivs[i + 1][1] for i in range(len(ivs) - 1)):
            hits.append(str(e))
    return hits


def main():
    res = dict(families=[], controls=[])
    for name, shape, e in FAMILIES:
        r = check(name, shape, e)
        res['families'].append(r)
        print('%-5s e*=%-5s ok=%s tiles=%s pattern=%s glue=%s g′=%s shared=%s' % (name, r.get('estar'), r['ok'], r.get('tiles'), r.get('pattern'),
              r.get('glue_fan'), r.get('gprime'), r.get('shared')) + ('' if r['ok'] else '  why: %s' % (r.get('why') or r.get('degenerate'))), flush=True)
    for name, shape in CONTROLS:
        h = scan_e(shape)
        res['controls'].append(dict(name=name, tiling_e=h[:5], n=len(h)))
        print('control %-7s limit tiles at e ∈ %s (n = %d)' % (name, h[:5], len(h)), flush=True)
    json.dump(res, open(OUT, 'w'), indent=1, default=str)
    print('→', OUT)


def main_all():
    main()
    rows = main2()
    res = json.load(open(OUT))
    res['second_order'] = rows
    # assertions (the theorem's hypotheses per family, and the κ check against the measured (G − G*)m²)
    ok = {r['name']: r['ok'] for r in res['families']}
    for nm in ('ST2', 'ST3', 'ST4', 'F3', 'WF-2', 'Y'): assert ok[nm], nm                          # non-degenerate
    for nm in ('N3', 'Z'): assert not ok[nm]                                                        # limit-degenerate …
    so = {r['name']: r for r in rows}
    for nm, up in (('N3', 't6<1'), ('Z', 't10<1')):                                                # … slack at second order,
        assert float(eval(so[nm]['t4>-1']['order1'])) > 0 and so[nm][up]['order1'] == so[nm]['t4>-1']['order1']   # both ends (reversal)
    for nm in ('ST1', 'F2', 'ST5', 'ST6'): assert ok[nm], nm                                        # the other four q ≤ 24 points
    for r in res['families']:                                                                       # exact scan finds e* (control fires)
        if r.get('estar') and r['ok']: assert r['estar'] in scan_e(dict((n, sh) for n, sh, _ in FAMILIES)[r['name']]), r['name']
    meas = {'WF-2': -0.059, 'N3': -0.217, 'Y': 0.149, 'Z': 0.0427}                                  # (G − G*)m² at m ≈ 25–80 (§s979 (3), above)
    for nm, k in meas.items(): assert abs(so[nm]['kappa'] - k) < 0.01, (nm, so[nm]['kappa'], k)
    assert all(c['n'] == 0 for c in res['controls'])                                                # controls: no limit tiling at any e
    json.dump(res, open(OUT, 'w'), indent=1, default=str)
    print('ALL ASSERTIONS HOLD →', OUT)



# ---- SECOND ORDER (s979): the α² corrections, for the κ of G = G* + κ/m² and for limit-degenerate constraints (N₃, Z) ----
def second_order(shape, estar, extra=None, glue=None):
    """Every constraint to O(α²) at ε = eα: 2cot α sin(xα) = 2x − (2x/3 + x³/3)α², cos(xα) = 1 − x²α²/2 (x = k₁e + k₂, k₀ even).
    Solves the gluing fan's designated pair for e = e* + e₂α²; returns e₂, κ = e₂π²/8 ((G − G*)m² → κ, G = e/2, α ≈ π/(2m)), and the α²
    coefficient of each EXTRA (limit-tight) constraint's slack at the junction."""
    import sympy as sp
    s, e, A = sp.symbols('s e A')                                        # A = α²
    def fan_sym(D):
        k0 = k1 = k2 = 0
        p = s
        cons = [(s, 'p0>0'), (1 - s, 's<1')]
        for nu, (sg, dl) in enumerate(D, start=1):
            cons.append((sg * p, 'dir%d' % nu))
            k0, k1, k2 = 1 - k0 - sg, -k1 + sg, -k2 - 2 * sg * dl
            x = k1 * e + k2
            w = 2 * x - (sp.Rational(2, 3) * x + x ** 3 / 3) * A
            cosp = 1 - x ** 2 * A / 2
            pn = -p + w
            t = (pn - p) / (2 * cosp)
            cons.append((1 - t, 't%d<1' % nu)); cons.append((1 + t, 't%d>-1' % nu))
            p = pn
        return {lab: sp.series(sp.expand(g), A, 0, 2).removeO() for g, lab in cons}
    J = len(shape) - 1
    if glue is None:
        r = check('tmp', shape, estar)
        gf = r['glue_fan'][0]
        end = r['ends'][gf]['tight_hi'] if gf == J else r['ends'][gf]['tight_lo']
        l1, l2 = [l for l in end][:2]
    else:
        gf, (l1, l2) = glue
    C = fan_sym(expand(shape[gf]))
    s1 = sp.solve(sp.Eq(C[l1], 0), s)[0]; s2 = sp.solve(sp.Eq(C[l2], 0), s)[0]
    Gf = sp.series(sp.expand(s1 - s2), A, 0, 2).removeO()
    e2 = sp.Symbol('e2')
    eq = sp.series(sp.expand(Gf.subs(e, sp.Rational(estar) + e2 * A)), A, 0, 2).removeO()
    sol = sp.solve(sp.Eq(eq.coeff(A, 1), 0), e2)
    e2v = sol[0] if sol else None
    out = dict(e2=str(e2v), kappa=float(e2v * sp.pi ** 2 / 8) if e2v is not None else None)
    if extra:
        sj = s1.subs(e, sp.Rational(estar) + e2v * A)
        for lab in extra:
            at = sj if lab.endswith('>-1') else 1                    # far-end partner at the launch end s = 1 (gluing fan on top; audit G29)
            sl = sp.series(sp.expand(C[lab].subs(s, at).subs(e, sp.Rational(estar) + e2v * A)), A, 0, 2).removeO()
            out[lab] = dict(order0=str(sp.nsimplify(sl.coeff(A, 0))), order1=str(sp.nsimplify(sl.coeff(A, 1))),
                            slack_m2=float(sl.coeff(A, 1) * sp.pi ** 2 / 4))
    return out


def main2():
    rows = []
    for name, shape, e in FAMILIES:
        if name in ('WF4', 'WF-4'): continue
        extra = {'N3': ['t4>-1', 't6<1'], 'Z': ['t4>-1', 't10<1']}.get(name)
        glue = {'N3': (0, ('dir2', 't10>-1')), 'Z': (0, ('dir3', 't14>-1'))}.get(name)   # limit-degenerate: designated by hand
        try:
            rows.append(dict(name=name, **second_order(shape, e, extra, glue)))
        except Exception as ex:
            rows.append(dict(name=name, error=str(ex)[:120]))
        print(rows[-1], flush=True)
    return rows


if __name__ == '__main__':
    main_all()
