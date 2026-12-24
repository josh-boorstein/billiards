"""[Deposit] TGT, Corollary 9.2 (2c = pi^2/(21 zeta(3)) = 0.39098...: the zeta identity of the tree tail). Run by run_tgt.py. Paper:
TGT = "Perpendicular beams in right triangles: above G = 1/4, every staying cell of the limit map has a closed-form region in each
panel, non-empty exactly from a threshold panel on" (in preparation).
Research name: probes/s1165_height_tail.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any) and this paragraph.

s1165 keeper: the area of the staying cells by HEIGHT — [TG-HEIGHT-TAIL] · PENDING AUDIT.
Ledger: general_triangles.md §s1165.  Object: T_G IV's cells W(B) in the staying zone Z (Thm 1, Thm 4: areas 1/(2 h0 h1 h),
sum 1/4); tgt's height H(W) = #R + #T (tgt Theorem B (B1): the panel-m region of W(B) is non-empty iff m >= 2H + 2).
D(k) := area of the cells with H > k.  Claims checked:
  (A) Zone area: area(U(Z)) = 1/(4 p r^2), (p, r) = (1,1) M_U (M_S = [[1,1],[0,1]], M_R = [[1,0],[2,1]], M_T = [[1,1],[2,1]]
      acting on theta^ = X - 1), and D(k) = sum over U with H(U) = k+1 and last letter R or T of area(U(Z)).  Compared with
      D(k) from IV's cell enumeration (areas 1/(2 h0 h1 h), h <= HX), k <= 6.  The zone partial sum (p r^2 <= CAP) is a LOWER
      bound and the enumeration (h <= HX) an UPPER bound of D(k) (positive terms dropped on each side), so the check is a
      SANDWICH: zone <= enumeration at both truncation levels, and the gap at (CAP, HX) = (1e8, 8000) is under half the gap at
      (1e7, 4000).  CONTROL that fires: the swapped form 1/(4 p^2 r) lies outside the sandwich.
      ⚠ s1165, disclosed: the first registered form of (A) — |gap| <= the enumeration's HX/2 -> HX drift + 1e-4 — FAILED
      (gap 2.4e-4 at k = 6): it ignored the zone side's truncation.  Pushing both (CAP 1e6 -> 1e9, HX 2000 -> 8000) closes the
      gap from both sides (k = 6: 0.027578 -> 0.028033 vs 0.028143 -> 0.028079), hence the sandwich form.
  (B) The vectors (1,1) M_V over all words V are exactly the coprime (a, b), a odd, b >= 1, each once (a + b <= NB).
  (C) sum_V (a + b)^-3 = (4/7) zeta(2)/zeta(3) - 1/2, so c := (1/8)(1 + 2 sum) = zeta(2)/(7 zeta(3)) = pi^2/(42 zeta(3)).
  (D) k D(k) -> c, from the exact series D(k) = sum_{V not ending in R} 1/(4 (a + 2 n b) b^2), n = k + 1 - H(V)
      (n >= 1 if V is empty or ends in S); and the domination input sum_V H(V)/(a + b)^3 (partial sums flatten).
PRIOR ART: rulings.py --grep zeta(3) / height / 1/(4pr -> none; general_triangles.md, cf_width_laws.md, claims.md,
  computational_findings.md, tex/tgtree, tex/tgt grepped for zeta(3), 7zeta(3), 42 -> only IV's area-sum zeta(3) sums
  (sec2_tree.tex, Prop 3.2's proof; §s1160d) — the total 1/4, not the height tail.
DATA: data_index.py not consulted (no store holds per-cell heights; the cells are regenerated exactly here).
Run: .venv/bin/python3.13 probes/s1165_height_tail.py   (~6 min)
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import math
from fractions import Fraction
import numpy as np

ZETA3 = 1.2020569031595942
C = math.pi**2 / (42 * ZETA3)


def step(a, b, L):
    return (a, a + b) if L == 'S' else (a + 2*b, b) if L == 'R' else (a + 2*b, a + b)


def enum_cells(HX, KMAX):
    """IV's cells by prepending letters to B (probes/s1163_ztail_constant.cells), with H tracked: area by height, h <= HX."""
    acc = np.zeros((KMAX + 2, 2))
    stack = [((0, 1), (1, 1), 0)]
    while stack:
        (n0, m0), (n1, m1), H = stack.pop()
        h0, h1 = n0 + m0, n1 + m1
        ar = 1.0 / (2 * h0 * h1 * (h0 + h1))
        acc[H, 1] += ar
        if h0 + h1 <= HX // 2: acc[H, 0] += ar
        for L in 'SRT':
            if L == 'S':   e0, e1, dH = (n0+m0, m0), (n1+m1, m1), 0
            elif L == 'R': e0, e1, dH = (n0, 2*n0+m0), (n1, 2*n1+m1), 1
            else:          e0, e1, dH = (n0+m0, 2*n0+m0), (n1+m1, 2*n1+m1), 1
            if sum(e0) + sum(e1) <= HX and H + dH <= KMAX + 1:
                stack.append((e0, e1, H + dH))
    return 0.25 - np.cumsum(acc, axis=0)          # D(k) at HX/2 and HX


def zone_D(KMAX, CAP, swapped=False):
    D = [0.0] * (KMAX + 2)
    stack = [(1, 1, 0, '')]
    while stack:
        a, b, H, last = stack.pop()
        if last in ('R', 'T'):
            D[H] += 1 / (4*a*a*b) if swapped else 1 / (4*a*b*b)
        for L in 'SRT':
            na, nb = step(a, b, L); nH = H + (L != 'S')
            if nH <= KMAX + 1 and na*nb*nb <= CAP:
                stack.append((na, nb, nH, L))
    return D


def check_A(KMAX=6):
    z1, z2, sw = zone_D(KMAX, 10**7), zone_D(KMAX, 10**8), zone_D(KMAX, 10**7, swapped=True)
    e1, e2 = enum_cells(4000, KMAX), enum_cells(8000, KMAX)
    ok = fire = True
    print('(A) k   zone 1e7   zone 1e8   enum 8000  enum 4000   gap ratio   swapped')
    for k in range(KMAX + 1):
        lo1, lo2, hi2, hi1 = z1[k + 1], z2[k + 1], e2[k, 1], e1[k, 1]
        ratio = (hi2 - lo2) / (hi1 - lo1)
        ok &= lo1 <= lo2 <= hi2 <= hi1 and ratio < 0.5
        fire &= not (lo1 <= sw[k + 1] <= hi1)
        print(f'    {k}   {lo1:.6f}   {lo2:.6f}   {hi2:.6f}   {hi1:.6f}   {ratio:.3f}       {sw[k + 1]:.6f}')
    print(f'(A) sandwich holds and closes (gap ratio < 1/2): {ok};  control (swapped) outside the sandwich: {fire}')
    return ok and fire


def words(N):
    """All words V with a + b <= N: rows (a, b, H, last letter code 0 empty / 1 S / 2 R / 3 T)."""
    rows, stack = [], [(1, 1, 0, 0)]
    while stack:
        a, b, H, last = stack.pop()
        rows.append((a, b, H, last))
        for i, L in enumerate('SRT'):
            na, nb = step(a, b, L)
            if na + nb <= N: stack.append((na, nb, H + (L != 'S'), i + 1))
    return np.array(rows, dtype=np.int64)


def check_B(NB=400):
    W = words(NB)
    got = sorted(map(tuple, W[:, :2].tolist()))
    want = sorted((a, b) for a in range(1, NB, 2) for b in range(1, NB - a + 1) if math.gcd(a, b) == 1)
    ok = got == want
    print(f'(B) vectors (1,1)M_V, a + b <= {NB}: {len(got)} words, = coprime pairs with a odd, each once: {ok}')
    return ok


def check_CD(N=3000):
    W = words(N); a, b, H, last = (W[:, i].astype(float) for i in range(4))
    s = a + b
    closed = (4/7) * (math.pi**2/6) / ZETA3 - 0.5
    print('(C) sum (a+b)^-3 over a+b <= M  vs closed (4/7)zeta(2)/zeta(3) - 1/2 =', f'{closed:.7f}')
    part = {M: float((s[s <= M]**-3).sum()) for M in (N // 4, N // 2, N)}
    for M, v in part.items(): print(f'      M={M}: {v:.7f}   gap {closed - v:.2e}')
    gaps = [closed - part[M] for M in (N // 4, N // 2, N)]
    okC = all(g > 0 for g in gaps) and 1.7 < gaps[0]/gaps[1] < 2.3 and 1.7 < gaps[1]/gaps[2] < 2.3   # tail ~ 1/M
    print(f'(C) partial sums approach the closed form from below with a 1/M tail: {okC};  c = {C:.6f}')
    sel = last != 2
    aa, bb, HH, nmin = a[sel], b[sel], H[sel], np.where(last[sel] == 3, 0, 1)
    print('(D) k      k D(k)     (from the exact series, V with a + b <= %d)' % N)
    vals = []
    for k in (14, 100, 300, 1000):
        n = k + 1 - HH; ok = n >= nmin
        kd = k * float((1 / (4 * (aa[ok] + 2*n[ok]*bb[ok]) * bb[ok]**2)).sum()); vals.append(kd)
        print(f'    {k:5d}  {kd:.6f}   c - kD = {C - kd:.2e}')
    okD = all(x < y for x, y in zip(vals, vals[1:])) and 0 < C - vals[-1] < 1e-3
    dom = {M: float((H[s <= M] / s[s <= M]**3).sum()) for M in (N // 4, N // 2, N)}
    print('(D) domination input sum H(V)/(a+b)^3:', {M: round(v, 5) for M, v in dom.items()})
    inc = [dom[N // 2] - dom[N // 4], dom[N] - dom[N // 2]]
    okDom = inc[1] < 0.75 * inc[0]
    print(f'(D) k D(k) increasing to within 1e-3 of c: {okD};  domination partial sums flatten (increments shrink): {okDom}')
    return okC and okD and okDom


if __name__ == '__main__':
    r = [check_A(), check_B(), check_CD()]
    print('ALL OK' if all(r) else f'FAILED: {r}')
