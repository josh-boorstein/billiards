"""[Deposit] Helper: the fan calculus -- fan(alpha, D), the interval of launches realising a step list D at angle alpha -- imported by
fig_kink.py, gap_5_28.py, overstep_lift.py. Paper: "Non-degenerate finite points of a limit map lift to irrational right triangles
with finitely many perpendicular beams" (in preparation). Research name: probes/s979_fancalc.py, copied verbatim except this
paragraph.

s979 — the FAN CALCULUS of §s979 (2): fan(α, D) → affine moments p_ν(s) = c_ν + e_ν s and the realised interval; stair(m, i) = D_i; chain_eq."""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
# s979 scratch: the FAN CALCULUS — for a step list D at angle α, the fan interval I(D, α) = {s : D is realised} from the affine
# moments p_ν(s) and offsets t_ν(s) (§s979 (1)'s (1)–(2) for a general step list; chord lemma (b′) for |Δ| ≤ m).
from mpmath import mp, mpf, cos, sin, cot, pi
mp.dps = 40

def fan(al, D):
    r = cot(al)
    psi = []; prev = mpf(0)
    for d in D:
        prev = pi - prev - 2 * d * al
        # reduce to (−π, π]
        while prev > pi: prev -= 2 * pi
        while prev <= -pi: prev += 2 * pi
        psi.append(prev)
    # p_ν(s) = c_ν + e_ν s
    c, e = [mpf(0)], [1]
    for ps in psi:
        c.append(-c[-1] + 2 * r * sin(ps)); e.append(-e[-1])
    cons = []     # list of (A, Bc, label): constraint A*s + Bc > 0
    for nu in range(1, len(D) + 1):
        if cos(psi[nu - 1]) <= 0:
            return None
        sg = 1 if D[nu - 1] > 0 else -1
        cons.append((sg * e[nu - 1], sg * c[nu - 1], 'p%d' % (nu - 1)))          # direction sense
        if True:
            den = 2 * cos(psi[nu - 1])
            A = (e[nu] - e[nu - 1]) / den; Bc = (c[nu] - c[nu - 1]) / den
            cons.append((-A, 1 - Bc, 't%d<1' % nu)); cons.append((A, 1 + Bc, 't%d>-1' % nu))
    headon = abs(psi[-1]) < mpf(10) ** -25
    tN = -(c[-2] + e[-2] * 0)  # placeholder
    lo, hi, blo, bhi = mpf(-10), mpf(10), None, None
    for A, Bc, lab in cons:
        if A > 0:
            v = -Bc / A
            if v > lo: lo, blo = v, lab
        elif A < 0:
            v = -Bc / A
            if v < hi: hi, bhi = v, lab
        elif Bc <= 0:
            return dict(empty=True, label=lab)
    # head-on hit offset t = −p_{n−1} must be in (−1, 1): add
    return dict(lo=lo, hi=hi, blo=blo, bhi=bhi, headon=headon, psi=psi, c=c, e=e)


def stair(m, i):
    """D_i = (m, m−1, …, m−2i+2, m−2i+2, …, m−1, m) — 4i − 2 hits."""
    down = list(range(m, m - 2 * i + 1, -1))
    return down + down[::-1]


def revconst(al, D):
    f = fan(al, D)
    return f['c'][len(D) - 1]


def chain_eq(al, Ds):
    """Ds top→bottom; lo of the bottom fan under automatic upper gluings (hi_1 = 1, lo_i = c_i − hi_i)."""
    hi = mpf(1)
    for D in Ds:
        lo = revconst(al, D) - hi
        hi = lo
    return lo
