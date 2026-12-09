"""[Deposit] Open problem 1 (Section 6), "One gluing": at each certified finite partition, the fans whose ends carry both an A-graze and an
O-graze, and the conditions that do not hold identically. Paper: "Irrational right triangles with finitely many perpendicular
beams". Research name: probes/s1083_one_gluing.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under
irrational_beams/) and this paragraph. Run through run_all.py.

s1083 — ONE GLUING (queue s1082-c; note tex/beamA §6 Open problem 2): at a finite L1 partition, (i) does some fan carry a
realised A–O coincidence, and (ii) is every non-identical condition the SAME equation (up to sign)?

OBJECT. A certified finite partition (probes/s973_exact_partition.certify): branches left to right, each end carrying ALL exactly-tied
graze labels (step, vertex), vertex ∈ {R, A, O}. A graze label on a fixed word defines a HEIGHT FUNCTION h(σ): the launch height at
which that word's step passes the vertex — in BN coordinates the height Im g(V) of the developed vertex image (s977_fan_identity's
word_graze). Fans = consecutive branch pairs (2k−1, 2k) (Prop. fans; centre = the R graze between them).
  • a CONDITION at an end = a pair of tied labels whose height functions are NOT identical in σ (two different vertex images at one
    height); at the top the labels against the constant 1 (Im A), at the bottom against 0 (Im O = Im R = 0); launch labels skipped.
  • a fan's TYPE SET = the vertex types in {A, O} among the tied labels at its two outer ends (bottom fan ∪ {O}: the leaf at s = 0 runs
    into O; top fan ∪ {A}: the leaf at s = 1 starts at A).
INSTRUMENT. Identity of height functions is tested by evaluation at 3 random σ′ mod p = 2^61 − 1 (exact arithmetic in F_p, √D taken in
F_p; D = σ′(4 − σ′)/4 a square), i.e. Schwartz–Zippel — interpolating degree-thousands polynomials is out for census words. Equal
up to sign = the value vectors agree up to one global sign.
PRE-REGISTERED.
  (C1) [the hand argument, §s1083 (1)] some fan's type set contains BOTH A and O. Could fail: if a fan's two ends touched different
       types, or a junction's first touched vertex were not tight on both sides, the chain O ⇝ A could switch type across a junction.
  (C2) reversal: each fan's lower-end and upper-end type sets are equal (the end leaves are one path reversed).
  (C3) ONE GLUING: all non-identical conditions of a point are ± ONE function. Could fail: two independent conditions (different
       companions, or an A–A / O–O condition that is non-identical).
  (C5) (added s1083 after 40 named rows: exactly one mixed fan at all 40, bottom 27 / top 9 / inner 4) exactly ONE fan has both
       types, and every non-identical condition sits at an end of it. Could fail: a second mixed fan, or a condition at another end.
  (C4) every non-identical condition CLASS contains a condition pairing an A label with an O label (top: an O-graze vs 1 = Im A;
       bottom: an A-graze vs 0 = Im O; an R-graze in the same class is the same height function — an R and an O image on one
       horizontal copy of L2 — so it is scored with its class, s1083 fix after the first named rows).
PRIOR ART: §s961 *Residual* (hand, NOT audited: Gauss–Bonnet on a fan ⇒ outer boundary chain of O/A vertices at angle π, consecutive
fans share the vertex hit from their common end, chain O ⇝ A — the existence half is one line from it); §s977 (1) / probes/
s977_fan_identity.py ((F4) one condition per point, 12/12 unit-census points, by interpolation); §s976 (4) (coincidence ends);
beaminf.tex Rem (rel. Tro05: "links of a chain of saddle connections from O to A bounding the fans"); rulings --grep 'A-O junction',
'one gluing', 'A-O coincidence', 'A-O connection', 'realised connection' → [NCYL-752]/[NCYL-759] only (not this question).
DATA: data/scratch/s1012/two_legs.json (121 stored certified points with minpolys: unit census, coincidence K5/12/20, T_G lifts,
conjugates); /workarea/billiards_deposit/irrational_beams/data/census_exact_all.json (the note's 804-row census, minpolys);
data_index --grep certified → no per-end condition store.
Usage: python probes/s1083_one_gluing.py named | census [start stop] → data/s1083_one_gluing_{named,census}.jsonl (one row per point)
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
import math
import os
import random
import sys
import time

import sympy as sp
from mpmath import mp, mpf

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import exact_partition as X

S = sp.Symbol('S')
PRIME = 2 ** 61 - 1                      # ≡ 3 mod 4: sqrt = D^((p+1)/4)
RNG = random.Random(1083)


# ---------- F_p trace of a fixed word ----------
def _inv(a): return pow(a % PRIME, PRIME - 2, PRIME)


def fp_points(k=3):
    pts = []
    while len(pts) < k:
        sg = RNG.randrange(5, PRIME - 5)
        D = sg * (4 - sg) % PRIME * _inv(4) % PRIME
        r = pow(D, (PRIME + 1) // 4, PRIME)
        if r * r % PRIME == D and r != 0:
            pts.append((sg, r))
    return pts


PTS = fp_points(3)


def graze_fp(word, step, vertex, pt):
    """height s at which the fixed word's step `step` passes `vertex`, at σ′ = pt (mod p). Mirrors s977_fan_identity.word_graze."""
    sg, t = pt
    p = PRIME
    cot = (sg * _inv(2)) % p * _inv(t) % p
    R, A, O = (0, 0), (0, 1), ((-cot) % p, 0)
    SIDES = dict(L1=(R, A), L2=(R, O), H=(O, A))
    VX = dict(L1=('R', 'A'), L2=('R', 'O'), H=('O', 'A'))
    px0, px1, py0, py1 = 0, 0, 0, 1
    d = (p - 1, 0)
    for k, name in enumerate(word[:step], start=1):
        P, Qp = SIDES[name]
        e = ((Qp[0] - P[0]) % p, (Qp[1] - P[1]) % p)
        den = (d[0] * e[1] - d[1] * e[0]) % p
        di = _inv(den)
        wx0, wx1, wy0, wy1 = (P[0] - px0) % p, (-px1) % p, (P[1] - py0) % p, (-py1) % p
        u0 = (wx0 * d[1] - wy0 * d[0]) * di % p; u1 = (wx1 * d[1] - wy1 * d[0]) * di % p
        t0 = (wx0 * e[1] - wy0 * e[0]) * di % p; t1 = (wx1 * e[1] - wy1 * e[0]) * di % p
        if k == step:
            assert vertex in VX[name], (vertex, name)
            target = 0 if vertex == VX[name][0] else 1
            return (target - u0) * _inv(u1) % p
        px0, px1 = (px0 + t0 * d[0]) % p, (px1 + t1 * d[0]) % p
        py0, py1 = (py0 + t0 * d[1]) % p, (py1 + t1 * d[1]) % p
        ee = (e[0] * e[0] + e[1] * e[1]) % p; dot = (d[0] * e[0] + d[1] * e[1]) % p
        f = 2 * dot * _inv(ee) % p
        d = ((f * e[0] - d[0]) % p, (f * e[1] - d[1]) % p)
    raise ValueError('step beyond word')


def hvec(word, step, vertex):
    return tuple(graze_fp(word, step, vertex, pt) for pt in PTS)


def neg(v): return tuple((-a) % PRIME for a in v)
def sub(a, b): return tuple((x - y) % PRIME for x, y in zip(a, b))
def const(c): return tuple(c % PRIME for _ in PTS)


# ---------- one point ----------
def root_near(co, x):
    m = sum(sp.Integer(c) * S ** (len(co) - 1 - i) for i, c in enumerate(co))
    target = 4 * math.cos(math.pi * x / 2) ** 2
    try:
        rts = [r for r in sp.Poly(m, S).nroots(n=130, maxsteps=2000) if r.is_real]
    except Exception:
        rts = [sp.Float((a + b) / 2, 130) for (a, b), _ in sp.Poly(m, S).intervals(eps=sp.Rational(1, 10 ** 60))]
    r = min(rts, key=lambda z: abs(float(z) - target))
    assert abs(float(r) - target) < 1e-5, (float(r), target)
    return m, mpf(str(r))


def labels_vec(word, labels):
    """distinct physical events (k, v) → list of (k, v, height vector); launch labels dropped."""
    out = []
    for k, v in X.graze_events(labels):
        if k == 0 or str(v).startswith('launch'):
            continue
        out.append((k, v, hvec(word, k, v)))
    return out


def analyse(co, x, name=''):
    t0 = time.time()
    m, sig = root_near(co, x)
    seeds, r = X.float_seeds(x)
    if seeds is None:                                   # narrow fans: retry finer (pencil edges)
        seeds, r = X.float_seeds(float(2 * mp.acos(mp.sqrt(sig) / 2) / mp.pi), eps=1e-13, budget=10 ** 9)
    if seeds is None:
        return dict(name=name, x=x, minpoly=co, status='float capped')
    c = X.certify(m, sig, seeds, verbose=False)
    if not c['CERTIFIED']:
        return dict(name=name, x=x, minpoly=co, status='not certified', n=len(seeds))
    bs = c['branches']
    n = len(bs)
    words = [b['word'].split() for b in bs]
    conds = []          # (where, types, vec)
    ends = []
    for i in range(1, n):
        evs = [('L',) + e for e in labels_vec(words[i - 1], bs[i - 1]['hi_ties'])] + \
              [('R',) + e for e in labels_vec(words[i], bs[i]['lo_ties'])]
        cls = []        # distinct height functions: [vec, set of (side,k,v)]
        for side, k, v, vec in evs:
            for c_ in cls:
                if c_[0] == vec:
                    c_[1].append((side, k, v)); break
            else:
                cls.append([vec, [(side, k, v)]])
        for c_ in cls[1:]:
            conds.append(dict(where='end%d' % i, a=sorted({l[2] for l in cls[0][1]}), b=sorted({l[2] for l in c_[1]}),
                              vec=sub(c_[0], cls[0][0])))
        ends.append(dict(i=i, s=bs[i]['lo'], classes=[sorted({l[2] for l in c_[1]}) for c_ in cls],
                         labels=[[list(l) for l in c_[1]] for c_ in cls]))
    for key, b, labs, cst, ctype in (('top', bs[-1], bs[-1]['hi_ties'], 1, 'A'), ('bottom', bs[0], bs[0]['lo_ties'], 0, 'O')):
        word = b['word'].split()
        for k, v, vec in labels_vec(word, labs):
            if k == 1:          # the launch side's own end (s977 convention): R/A on L1 at s = 1, O via the first hit at s = 0
                continue
            dv = sub(vec, const(cst))
            if any(dv):
                conds.append(dict(where=key, a=[ctype], b=[v], vec=dv))
    # identity classes of the conditions up to sign
    reps = []
    for cd in conds:
        for j, rv in enumerate(reps):
            if cd['vec'] == rv or cd['vec'] == neg(rv):
                cd['cls'] = j; break
        else:
            cd['cls'] = len(reps); reps.append(cd['vec'])
    for cd in conds:
        ts = set(cd['a']) | set(cd['b'])
        cd['AO'] = ('A' in cd['a'] and 'O' in cd['b']) or ('O' in cd['a'] and 'A' in cd['b'])
        cd['types'] = '%s-%s' % ('/'.join(cd['a']), '/'.join(cd['b']))
        del cd['vec']
    # fan type sets
    fans = []
    for k in range(n // 2):
        lo_t = {v for _, v in X.graze_events(bs[2 * k]['lo_ties']) if v in ('A', 'O')}
        hi_t = {v for _, v in X.graze_events(bs[2 * k + 1]['hi_ties']) if v in ('A', 'O')}
        if k == 0:
            lo_t |= {'O'}
        if k == n // 2 - 1:
            hi_t |= {'A'}
        fans.append(dict(k=k + 1, lo=sorted(lo_t), hi=sorted(hi_t), centre=bs[2 * k]['hi'],
                         centre_R=any(v == 'R' for _, v in X.graze_events(bs[2 * k]['hi_ties']))))
    mixed = [f['k'] for f in fans if {'A', 'O'} <= set(f['lo']) | set(f['hi'])]
    ends_of = set()
    for k in mixed:                                    # end labels of the mixed fan(s): lower end, upper end
        ends_of |= {'bottom' if k == 1 else 'end%d' % (2 * k - 2), 'top' if k == n // 2 else 'end%d' % (2 * k)}
    at_mixed = all(cd['where'] in ends_of for cd in conds)
    C1 = any({'A', 'O'} <= set(f['lo']) | set(f['hi']) for f in fans)
    C1_strict = any({'A', 'O'} <= set(f['lo']) and {'A', 'O'} <= set(f['hi']) for f in fans)
    C2 = all(set(f['lo']) == set(f['hi']) for f in fans[1:-1]) if n >= 6 else None   # bottom/top fans carry the added types
    return dict(name=name, x=x, minpoly=co, degree=len(co) - 1, status='ok', n=n, nref=[len(w) for w in words],
                sign_margin=c['sign_margin'], fans=fans, conds=conds, n_conds=len(conds), n_classes=len(reps),
                n_mixed=len(mixed), mixed=mixed, conds_at_mixed=at_mixed, C1=C1, C1_strict=C1_strict, C2_inner=C2, C3=len(reps) == 1, C4=all(any(cd['AO'] for cd in conds if cd['cls'] == j) for j in range(len(reps))),
                ends=ends, sec=round(time.time() - t0, 1))


def named_points():
    pts = [dict(name='s1012_L1_a', minpoly=[1, -6, 8, -1], x=0.5405511384),
           dict(name='s1012_L1_b', minpoly=[1, -7, 12, -1], x=0.3838783371),
           dict(name='L12_a', minpoly=[1, -5, 5, 1], x=None, sigma=1.688892),
           dict(name='L12_b', minpoly=[1, -7, 15, -9, -1], x=None, sigma=1.262360),
           dict(name='pencil_edge_10', minpoly=[1, -11, 45, -86, 77, -23, 1], x=0.3011135460)]
    for p in pts:
        if p['x'] is None:
            p['x'] = 2 * math.acos(math.sqrt(p['sigma']) / 2) / math.pi
    T = json.load(open('data/two_legs.json'))['stored']
    seen = set()
    order = {'tg_lift': 0, 'coinc_K20': 1, 'coinc_K12': 2, 'coinc_K5': 3, 'conjugates': 4, 'unit_census': 5}
    for r in sorted(T, key=lambda r: order.get(r['src'], 9)):
        key = round(r['x'], 9)
        if key in seen:
            continue
        seen.add(key)
        pts.append(dict(name=r['src'], minpoly=r['minpoly'], x=r['x']))
    return pts


def census_points():
    R = json.load(open('data/census_exact_all.json'))
    seen, out = set(), []
    for r in R:
        if not (r.get('CERTIFIED') and r.get('irrational')):
            continue
        key = round(r['x'], 9)
        if key in seen:
            continue
        seen.add(key)
        out.append(dict(name='census_n%d' % r['n_exact'], minpoly=r['minpoly'], x=r['x']))
    random.Random(1083).shuffle(out)                   # s1083: a partial run is then a uniform sample, not the small-x end
    return out


def run(pts, out):
    done = set()
    if os.path.exists(out):
        for line in open(out):
            r = json.loads(line)
            if r['status'] == 'ok':                     # failed rows are retried (later rows supersede)
                done.add(round(r['x'], 9))
    with open(out, 'a') as f:
        for p in pts:
            if round(p['x'], 9) in done:
                continue
            try:
                o = analyse(p['minpoly'], p['x'], p['name'])
            except Exception as ex:                       # record, don't stop the sweep
                o = dict(name=p['name'], x=p['x'], minpoly=p['minpoly'], status='error: %s' % str(ex)[:200])
            f.write(json.dumps(o, default=str) + '\n'); f.flush()
            if o['status'] == 'ok':
                bad = [(c['where'], c['types'], c['cls']) for c in o['conds']]
                print(f"{p['name']:14s} x={p['x']:.10f} deg={o['degree']:2d} n={o['n']:2d} conds={o['n_conds']} classes={o['n_classes']} "
                      f"C1={o['C1']} C2={o['C2_inner']} C4={o['C4']} {bad[:6]} ({o['sec']}s)", flush=True)
            else:
                print(f"{p['name']:14s} x={p['x']:.10f} {o['status']}", flush=True)


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'named':
        run(named_points(), 'data/one_gluing_named.jsonl')
    elif mode == 'census':
        pts = census_points()
        a, b = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, len(pts))
        run(pts[a:b], 'data/one_gluing_census.jsonl')
    elif mode == 'one':
        co = [int(c) for c in sys.argv[2].split(',')]
        o = analyse(co, float(sys.argv[3]))
        print(json.dumps({k: v for k, v in o.items() if k != 'ends'}, default=str, indent=1))
