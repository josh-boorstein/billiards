"""[Deposit] Helper of upper_lib.py: an earlier auditor's independent code (direct Aaronson-Keane simulation, continued fractions, coprime
enumeration). Paper III: "The limit map of perpendicular beams in right triangles III: one continued-fraction rule for the staying
finite points on the bottom strip of every scale". Research name: data/scratch/s1004/audit/lib.py, copied verbatim except imports
(deposit names), paths (data/ and figs/ under tg_limit_map/) and this paragraph.

s1004 audit — independent exact helpers (no import of the keeper's phi_cells/nf_walk/ak_cells for the tested objects).

tg_int     : T_G orbit in integer arithmetic (own transcription of s663's T; cross-checked against s990_two_room.tg_outcome).
ak_ret     : Aaronson-Keane first return by DIRECT simulation (S_1 = +1 at u0 in (1/2,1], f = -1 on (0,1/2], +1 on (1/2,1]),
             returns (tau, u_last) or None (never returns; period argument for rational theta).
ak_cells_sim: A(theta) cells in v = 2(1-u0) for rational theta = c/D, from atom-by-atom simulation (itinerary comparison).
phi        : the [NF-SIXTH] involution computed pointwise from ak_ret in the charts stated in §s1004 (2).
nf_point   : the [NF-SIXTH] walk from a launch u.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import math
from fractions import Fraction as Fr

H = Fr(1, 2)


def tg_int(G, s, cap):
    """exact T_G leg orbit from (m, g) = (0, s/2); 'climb' at |m| >= 3, 'fold' at the fold test, else 'cap'."""
    p, q = G.numerator, G.denominator
    N = 2 * q * (2 * s.denominator)            # g = s/2 has denominator 2 den(s) | N; G*N integer; N even
    Gi = p * (N // q)
    g = s.numerator * (N // (2 * s.denominator))
    m, mx = 0, 0
    halfN = N // 2
    for _ in range(cap):
        mp = m + (1 if g > 0 else -1)
        c = mp * Gi + N * ((g - mp * Gi + halfN) // N)
        g = g - 2 * c
        m = mp
        mx = max(mx, abs(m))
        if mx >= 3:
            return 'climb'
        if abs(m) == 1 and m == -(1 if g > 0 else -1) and abs(g) < halfN:
            return 'fold'
    return 'cap'


def ak_ret(th, u0):
    """direct AK first return; th, u0 Fractions, u0 in (1/2, 1]. -> (tau, u_last) or None."""
    th = th - math.floor(th)
    M = math.lcm(th.denominator, u0.denominator, 2)
    T, u, half = th.numerator * (M // th.denominator), u0.numerator * (M // u0.denominator), M // 2
    assert half < u <= M
    D = th.denominator
    S, n = 1, 0
    cap = D * (D + 3) + 10
    while n < cap:
        u = (u + T) % M
        if u == 0:
            u = M
        S += 1 if u > half else -1
        n += 1
        if S == 0:
            return n + 1, Fr(u, M)
    return None


def ak_cells_sim(th):
    """A(th) for rational th = c/D, in v in [0,1): list of (a, b, kind) with kind 'c'/'open', from 1/D-atom simulation."""
    th = th - math.floor(th)
    D = th.denominator
    M = 2 * D
    T, half = th.numerator * (M // D), M // 2
    atoms = []
    for k in range(D):                      # v-atom (k/D, (k+1)/D), centre v = (2k+1)/(2D), u0 = 1 - v/2 = 1 - (2k+1)/(4D)
        # itinerary: use u in units 1/(4D) to place the centre exactly
        MM = 4 * D
        u = MM - (2 * k + 1)
        TT = th.numerator * 4
        S, it, n = 1, [], 0
        cap = D * (D + 3) + 10
        ret = None
        while n < cap:
            u = (u + TT) % MM
            if u == 0: u = MM
            f = 1 if u > MM // 2 else -1
            S += f; n += 1; it.append(f)
            if S == 0:
                ret = n; break
        atoms.append((tuple(it) if ret else None))
    cells = []
    k = 0
    while k < D:
        j = k
        while j + 1 < D and atoms[j + 1] is not None and atoms[j + 1] == atoms[k]:
            j += 1
        if atoms[k] is None:
            # open atoms: group consecutive open atoms only if itineraries equal up to cap (treat each separately, then merge)
            j = k
            while j + 1 < D and atoms[j + 1] is None:
                j += 1
            cells.append((Fr(k, D), Fr(j + 1, D), 'open'))
        else:
            cells.append((Fr(k, D), Fr(j + 1, D), 'c'))
        k = j + 1
    return cells


def phi(G, u):
    """[NF-SIXTH]'s Phi at u (pointwise, own AK). -> v or 'open'. charts: room 1 t1 = 1 - u/(3G), door r = (4G - u)/G."""
    if 0 < u < 3 * G:
        th = Fr(1) / (6 * G); t = 1 - u / (3 * G)
        r = ak_ret(th, 1 - t / 2)
        if r is None: return 'open'
        return 3 * G * (1 - 2 * r[1])
    if 3 * G < u < 4 * G:
        th = Fr(1) / (2 * G); t = (4 * G - u) / G
        r = ak_ret(th, 1 - t / 2)
        if r is None: return 'open'
        return 4 * G - G * 2 * r[1]
    raise ValueError('u outside charts / on the chart seam')


def nf_point(G, u, cap=10000, trace=False):
    path = [u]
    for _ in range(cap):
        v = phi(G, u)
        if v == 'open': return ('open', path) if trace else 'open'
        path.append(v)
        if v < H - 2 * G: return ('climb', path) if trace else 'climb'
        if v <= 1 - 4 * G: return ('fold', path) if trace else 'fold'
        assert v <= 4 * G
        u = 1 - v
        path.append(u)
    return ('cap', path) if trace else 'cap'


def full_outcome(G, s):
    """whole-leg outcome predicted by §s1004 (1)-(2): s < 4G folds at once; u in [4G, 1-4G) folds at once; else NF from u."""
    if s < 4 * G: return 'fold'
    u = s / 2 + H - 4 * G
    if 4 * G <= u < 1 - 4 * G: return 'fold'
    return nf_point(G, u)


def cf(x):
    out = []
    while True:
        a = math.floor(x); out.append(a); x -= a
        if x == 0: return out
        x = 1 / x


def wcf_rule(G):
    c = cf(1 / (2 * G))
    assert c[0] == 5
    a = c[1:]; n = len(a)
    return n % 2 == 1 and a[0] % 2 == 1 and all(x % 2 == 0 for x in a[1:])     # NOTE: no 'a1 >= 3 if n = 1' clause (tested)


def coprime(qlo, qhi, lo, hi):
    for q in range(qlo, qhi + 1):
        for p in range(int(lo * q), int(hi * q) + 2):
            G = Fr(p, q)
            if math.gcd(p, q) == 1 and lo < G < hi: yield G
