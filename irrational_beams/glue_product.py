"""[Deposit] Theorem 1, the word (1.5) against the alternating sum of the cells' pairs at every class point of scale -1 with Q <= 60 (run with
60: 139 points), the roots of (1.6) against the zeros of the gluing gap gamma at alpha = 0.02, 0.05 (floating point), and the
control without the shift Z^m. Also imported by glue_census.py, glue_fig_tiling.py, glue_fig_copy.py (V, cell_words, pair). Paper:
"Irrational right triangles with finitely many perpendicular beams: the angle equations of a continued-fraction class are matrix
products" (the gluing note, in preparation). Research name: probes/s1106_gluing_product.py, copied verbatim except imports
(deposit names), paths (data/ and figs/ under irrational_beams/) and this paragraph. Run through run_glue.py.

s1106 (user: explore the gluing curve as a whole; a more satisfying picture than the Taylor series): at scale K = -1 the
GLUING CURVE of every class point is a PRODUCT OF 2x2 MATRICES OF DIRICHLET KERNELS, one per pair of CF digits.

OBJECTS. z := e^{2i alpha}. For a cell with step word of length ell (perpendicular closing hit ell), its pair
(P0, P1)(z) := (sum over hits i with k1_i = 0, sum over hits with |k1_i| = 1) of (-1)^i z^{k2_i/2}  (at K = -1 every hit has k1 in {0, 1}).
Its reversal centre (beamcorr lem:reversal: the cell is symmetric about c/2) is EXACTLY c = -2 cot(alpha) Im[P0(z) + e^{i eps} P1(z)]
(recursion (3.x): P_ell = -P_{ell-1}, psi_ell = 0).
CLAIMS CHECKED HERE (exact rational arithmetic at rational z0, and floats for the curve):
 (A) TILING FORM OF THE GLUING EQUATION: on the gluing curve sum_j (-1)^{N-1-j} c_j = 1 (cells j = 0..N-1 bottom to top): the
     cells are symmetric, lo_{j+1} = c_j - lo_j at every junction, lo_0 = 0 and the top end is s = 1. Checked: the roots in e of
     T(e, alpha) := sum_j (-1)^{N-1-j} c_j - 1 and of the designated-pair gap gamma (s1106_gluing_profile.gamma_rec) agree.
 (B) RENORMALIZATION: for theta = [0; c1, c2 + theta''] (c2 = 4m), every cell of theta in (0, zeta) has pair M(c1, c2) (pair of the
     corresponding cell of theta''), M(c, 4m) = (z-1)^{-1} [[-R_c, -2 z^{m+1}(1+z) D_c], [2(1+z) D_c, z^{m+1} z^c R_c(1/z)]],
     D_c = 1 + z + ... + z^{c-1}, R_c = 1 + 3z + 4z^2 + ... + 4z^c = 4 D_{c+1} - 3 - z; and the c1 rungs on top, rung i (closing at
     hit 4i + 2, i = 0 the top cell) have pair (2 D_{i+1} - 1, -(2 D_i + z^i)).
 (B') M(c, 4m) = B^c Z^m with B = N(1) Z = (z-1)^{-1}[[-(1+3z), -2z(1+z)], [2(1+z), z(z+3)]] (eigenvalues 1, z), Z = diag(1, z),
     and rung i = B^i u, u = (1, -1); so V = f^{c1} Z^{m1} f^{c3} ... f^{c_{2n-1}} Z^{m_n} f(0), f(V) = u - B V
     (data/scratch/s1106/malg.py, fword.py: 139/139 class points Q <= 60).
 (C) HENCE V(theta) := sum_j (-1)^{N-1-j} (pair of cell j) satisfies V(theta) = Rung(c1) + (-1)^{c1} M(c1, c2) V(theta''),
     Rung(c) = sum_{i<c} (-1)^i (rung i), V = (1, -1) at theta'' = 1 (G = 1/4, one cell (m, m)); and the gluing curve is
     -2 cot(alpha) Im[V0(e^{2i alpha}) + e^{i eps} V1(e^{2i alpha})] = 1.
PRIOR ART: §s1106 (1)-(4) (this session); [NCYL-193] (heights as parity-signed local times, finite a1); §s972 (6) (boundary heights
are Dirichlet kernels); T_G III prop:renorm (rungs (R), copy (S)) -- the cells, not their exponential sums; FPA §4.1 ((F)'s kernel);
rulings.py 'transfer matrix' / 'exponential sum' / 'matrix product' -> none.
DATA: none (exact recomputation). CONTROL: M without the shift z^{m+1} (m := 0) must fail (B) for c2 >= 8.
Exploratory (the formulas were read off fits in data/scratch/s1106/), then checked here on every class point Q <= Qmax."""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import math, sys, random
from fractions import Fraction as Fr
import lift_check as L
from e2_digit_poly import G_of
from lift_shapes import shape_of
from strip_lift import ks
from gluing_profile import word, gamma_rec
from tower_lift import in_class
from selfsim_towers import cf


def D(c, z): return sum(z ** i for i in range(c))
def R(c, z): return 4 * D(c + 1, z) - 3 - z
def M(c, c2, z, shift=True):
    m = c2 // 4 if shift else 0; s = z ** (m + 1); d = z - 1
    return [[-R(c, z) / d, -2 * s * (1 + z) * D(c, z) / d], [2 * (1 + z) * D(c, z) / d, s * z ** c * R(c, 1 / z) / d]]
def mv(A, v): return [A[0][0] * v[0] + A[0][1] * v[1], A[1][0] * v[0] + A[1][1] * v[1]]
def rung(i, z): return [2 * D(i + 1, z) - 1, -(2 * D(i, z) + z ** i)]


def V(digits, z, shift=True):
    """digits = CF of theta* = [0; c1, ..., c_2n], c_2n = 4m + 1 (even length)."""
    pairs = [(digits[i], digits[i + 1]) for i in range(0, len(digits), 2)]
    pairs[-1] = (pairs[-1][0], pairs[-1][1] - 1)
    v = [z ** 0, -z ** 0]
    for c, c2 in reversed(pairs):
        Mv = mv(M(c, c2, z, shift), v); sg = (-1) ** c
        rg = [sum((-1) ** i * rung(i, z)[k] for i in range(c)) for k in (0, 1)]
        v = [rg[0] + sg * Mv[0], rg[1] + sg * Mv[1]]
    return v


def cell_words(digits):
    G = G_of(-1, digits); op, fans, shape = shape_of(G)
    assert op == 0
    return G, [[(w[2], w[3]) for w in ks(L.expand(tok))] for tok in shape[::-1]]     # bottom -> top


def pair(W, z):
    P = [0 * z, 0 * z]
    for i, (k1, k2) in enumerate(W, 1): P[abs(k1)] += (-1) ** i * z ** (k2 // 2)
    return P


def T_formula(digits, e, a):
    z = complex(math.cos(2 * a), math.sin(2 * a)); v = V(digits, z)
    return -2 / math.tan(a) * (v[0] + complex(math.cos(e * a), math.sin(e * a)) * v[1]).imag - 1


def root(f, lo, hi):
    flo = f(lo)
    for _ in range(100):
        mid = (lo + hi) / 2; fm = f(mid)
        if (fm > 0) == (flo > 0): lo, flo = mid, fm
        else: hi = mid
    return (lo + hi) / 2


if __name__ == '__main__':
    Qmax = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    pts = []
    for Q in range(2, Qmax + 1):
        for P in range(1, Q):
            th = Fr(P, Q)
            if th.denominator != Q or not in_class(th): continue
            d = cf(th)
            if len(d) % 2: d = d[:-1] + [d[-1] - 1, 1]
            pts.append(d)
    ZS = [Fr(3, 2), Fr(-5, 7), Fr(2, 9)]
    nB = nC = nA = nctrl = nctrl_tot = 0; worst = 0.0; fails = []
    for d in pts:
        G, Ws = cell_words(d); N = len(Ws)
        # (C) the recursion = the alternating sum of the actual cells' pairs, exactly
        okC = all(V(d, z) == [sum((-1) ** (N - 1 - j) * pair(W, z)[k] for j, W in enumerate(Ws)) for k in (0, 1)] for z in ZS)
        nC += okC
        if not okC: fails.append(('C', d))
        # control: no shift
        if any(d[i] >= 8 for i in range(1, len(d) - 1, 2)) or d[-1] >= 9:
            nctrl_tot += 1
            nctrl += any(V(d, z, shift=False) != V(d, z) for z in ZS)
        # (A) the curve: roots of T_formula and of gamma agree at alpha = 0.02, 0.05
        Gg, h, eps, Wg = word(-1, d); e0 = 2 * float(G)
        for a in (0.02, 0.05):
            rT = root(lambda e: T_formula(d, e, a), e0 - 0.04, e0 + 0.04)
            rg = root(lambda e: gamma_rec(-1, e / 2, h, eps, Wg, a), e0 - 0.04, e0 + 0.04)
            worst = max(worst, abs(rT - rg))
        nA += 1
    print(f'class points K = -1, Q <= {Qmax}: {len(pts)}')
    print(f'(C) recursion == alternating sum of the cells\' exact pairs (3 rational z): {nC}/{len(pts)}  fails {fails[:5]}')
    print(f'(A) gluing roots: product formula vs designated pair, alpha = 0.02, 0.05: max |diff| = {worst:.2e} over {nA} points')
    print(f'CONTROL (no z^(m+1) shift) changes V on {nctrl}/{nctrl_tot} points with some c_2i >= 8 (must be all)')
