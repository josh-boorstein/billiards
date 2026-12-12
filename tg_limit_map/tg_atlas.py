"""[Deposit] Library: the exact polygon atlas of the leg partition of T_G over the panel (e, s) (Proposition 0(iii), Lemma 4.1 of I), imported
by fig_atlas.py and fig_above.py. Paper I: "The limit map of perpendicular beams in right triangles I: the integer atlas and the
finite points". Research name: engine/tg_atlas.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under
tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

tg_atlas — the EXACT polygon atlas of the T_G leg partition over the panel (G, s) in (0, 1)^2.

OBJECT. The limit calculus T_G (general_triangles.md §s980/§s983, Theorem K of paper 2; the map drawn by
probes/s993_tg_picture.py): state (k1, k2, p), launch (0, 0, s), e = 2G, one step
    sg = sgn p;  k1' = -k1 + sg;  F = -p + k1' e - k2;  d = round(F / (2 sg));  k2' = -k2 - 2 sg d;
    p' = -p + 2 (k1' e + k2');           close when k1' = k2' = 0;  ell = the hit count at closure.
p is AFFINE in (e, s) with INTEGER coefficients along any itinerary, and every decision is the sign of an affine
form (p = 0, or sg F = 2d +- 1). So a set of launches with one itinerary is a CONVEX POLYGON in the (e, s) plane with
rational vertices, its edges on lines s = a + b e (cf. cf_width_laws.md §s663 (3): every cell endpoint lies on a line
s = p + 2qG). This module builds those polygons by exact splitting (Fractions; no float decision anywhere).

API.
    atlas(e_lo, e_hi, s_lo=0, s_hi=1, Lmax=60, amin=Fraction(1, 10**9)) -> list of Cell
        Cell = dict(poly=[(e, s), ...] CCW Fractions, ell=int or None, word=tuple of (k1, k2) per hit,
                    p=(a, b, c) the final p = a e + b s + c, kind='closed' | 'cap' | 'tiny')
        'cap' = still open after Lmax hits; 'tiny' = area below amin (dropped from further splitting).
    ell_point(e, s, cap) -> ell (0 if not closed by cap): the pointwise exact walk (same step, Fractions).
    area(poly), crosses(poly, e) -> (s_lo, s_hi) or None: the cell's section by the vertical line at e.
    check(cells, e_lo, e_hi, s_lo, s_hi, npts, seed) -> dict: tiling (areas sum exactly) and pointwise agreement.
G = e / 2 throughout; pass e-intervals (the whole panel is e in (0, 2)).

PRIOR ART: rulings.py --grep polygon / (s, e) plane / parameter plane / atlas / over (G, s) -> nothing on this object;
§s663 (3) (the line arrangement, derived); probes/s993_tg_picture.py (float, per pixel; its ell_exact is the reference
here); paper 2 Fig. 3(b) (cells in the (s, e) plane near e* = 3/4, local). DATA: data_index.py --grep atlas -> none.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
from fractions import Fraction as Fr
import math, random

HALF = Fr(1, 2)


def _val(f, v):
    return f[0] * v[0] + f[1] * v[1] + f[2]


def clip(poly, f):
    """part of convex poly (CCW list of vertices) where f >= 0 (f = (a, b, c): a e + b s + c)."""
    out = []
    n = len(poly)
    for i in range(n):
        P, Q = poly[i], poly[(i + 1) % n]
        fp, fq = _val(f, P), _val(f, Q)
        if fp >= 0:
            out.append(P)
        if (fp > 0 and fq < 0) or (fp < 0 and fq > 0):
            t = fp / (fp - fq)
            out.append((P[0] + t * (Q[0] - P[0]), P[1] + t * (Q[1] - P[1])))
    # drop repeated vertices
    res = []
    for v in out:
        if not res or res[-1] != v:
            res.append(v)
    if len(res) > 1 and res[0] == res[-1]:
        res.pop()
    return res


def area(poly):
    n = len(poly)
    if n < 3:
        return Fr(0)
    return abs(sum(poly[i][0] * poly[(i + 1) % n][1] - poly[(i + 1) % n][0] * poly[i][1] for i in range(n))) / 2


def _range(poly, f):
    vals = [_val(f, v) for v in poly]
    return min(vals), max(vals)


def atlas(e_lo, e_hi, s_lo=Fr(0), s_hi=Fr(1), Lmax=60, amin=Fr(1, 10**9)):
    e_lo, e_hi, s_lo, s_hi = Fr(e_lo), Fr(e_hi), Fr(s_lo), Fr(s_hi)
    box = [(e_lo, s_lo), (e_hi, s_lo), (e_hi, s_hi), (e_lo, s_hi)]
    out = []
    stack: list = [(box, 0, 0, (0, 1, 0), 0, ())]         # poly, k1, k2, p, hits so far, word
    while stack:
        poly, k1, k2, p, n, word = stack.pop()
        if area(poly) < amin:
            out.append(dict(poly=poly, ell=None, word=word, p=p, kind='tiny'))
            continue
        if n >= Lmax:
            out.append(dict(poly=poly, ell=None, word=word, p=p, kind='cap'))
            continue
        lo, hi = _range(poly, p)
        for sg in ((1,) if lo >= 0 else (-1,) if hi <= 0 else (1, -1)):
            pc = clip(poly, (sg * p[0], sg * p[1], sg * p[2]))
            if area(pc) == 0:
                continue
            k1n = -k1 + sg
            F = (-p[0] + k1n, -p[1], -p[2] - k2)            # F = -p + k1n e - k2
            G2 = (sg * F[0], sg * F[1], sg * F[2])          # sg F ; d = floor(sg F / 2 + 1/2)
            glo, ghi = _range(pc, G2)
            for d in range(math.floor(glo / 2 + HALF), math.floor(ghi / 2 + HALF) + 1):
                piece = clip(pc, (G2[0], G2[1], G2[2] - (2 * d - 1)))          # sg F >= 2d - 1
                piece = clip(piece, (-G2[0], -G2[1], (2 * d + 1) - G2[2]))     # sg F <= 2d + 1
                if area(piece) == 0:
                    continue
                k2n = -k2 - 2 * sg * d
                w = word + ((k1n, k2n),)
                if k1n == 0 and k2n == 0:
                    out.append(dict(poly=piece, ell=n + 1, word=w, p=p, kind='closed'))
                    continue
                pn = (-p[0] + 2 * k1n, -p[1], -p[2] + 2 * k2n)                   # p' = -p + 2(k1n e + k2n)
                stack.append((piece, k1n, k2n, pn, n + 1, w))
    return out


def ell_point(e, s, cap):
    """the exact pointwise walk (s993_tg_picture.ell_exact's step); e = 2G."""
    k1, k2, p = 0, 0, Fr(s)
    e = Fr(e)
    for n in range(1, cap + 1):
        sg = 1 if p > 0 else -1
        k1n = -k1 + sg
        F = -p + k1n * e - k2
        d = math.floor(F / (2 * sg) + HALF)
        k2n = -k2 - 2 * sg * d
        if k1n == 0 and k2n == 0:
            return n
        p = -p + 2 * (k1n * e + k2n)
        k1, k2 = k1n, k2n
    return 0


def inside(poly, v):
    """strict interior test for a convex CCW-or-CW polygon."""
    n = len(poly)
    sgn = 0
    for i in range(n):
        P, Q = poly[i], poly[(i + 1) % n]
        c = (Q[0] - P[0]) * (v[1] - P[1]) - (Q[1] - P[1]) * (v[0] - P[0])
        if c == 0:
            return False
        if sgn == 0:
            sgn = 1 if c > 0 else -1
        elif (c > 0) != (sgn > 0):
            return False
    return True


def crosses(poly, e):
    """section of the cell by the vertical line at e: (s_lo, s_hi) or None."""
    e = Fr(e)
    pts = []
    n = len(poly)
    for i in range(n):
        P, Q = poly[i], poly[(i + 1) % n]
        if P[0] == e:
            pts.append(P[1])
        if (P[0] - e) * (Q[0] - e) < 0:
            t = (e - P[0]) / (Q[0] - P[0])
            pts.append(P[1] + t * (Q[1] - P[1]))
    if len(pts) < 2:
        return None
    lo, hi = min(pts), max(pts)
    return (lo, hi) if hi > lo else None


def check(cells, e_lo, e_hi, s_lo=0, s_hi=1, npts=400, seed=1):
    tot = sum(area(c['poly']) for c in cells)
    want = (Fr(e_hi) - Fr(e_lo)) * (Fr(s_hi) - Fr(s_lo))
    rng = random.Random(seed)
    closed = [c for c in cells if c['kind'] == 'closed']
    Lmax = max([c['ell'] for c in closed] + [1])
    mism = found = 0
    for _ in range(npts):
        v = (Fr(e_lo) + (Fr(e_hi) - Fr(e_lo)) * Fr(rng.randrange(10**9), 10**9),
             Fr(s_lo) + (Fr(s_hi) - Fr(s_lo)) * Fr(rng.randrange(10**9), 10**9))
        hit = [c for c in cells if inside(c['poly'], v)]
        if len(hit) != 1:
            mism += 1
            continue
        c = hit[0]
        ep = ell_point(v[0], v[1], Lmax)
        if c['kind'] == 'closed':
            found += 1
            mism += (ep != c['ell'])
        else:
            mism += (ep != 0 and ep <= Lmax and c['kind'] == 'cap')
    return dict(area_ok=(tot == want), area=float(tot), want=float(want), pts=npts, closed_pts=found, mismatches=mism)


if __name__ == '__main__':
    import sys, time
    e_lo, e_hi, L = Fr(sys.argv[1]), Fr(sys.argv[2]), int(sys.argv[3])
    t = time.time()
    C = atlas(e_lo, e_hi, Lmax=L)
    from collections import Counter
    print(len(C), 'cells', Counter(c['kind'] for c in C), f'{time.time() - t:.1f}s')
    print(check(C, e_lo, e_hi, npts=300))
