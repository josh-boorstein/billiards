"""[Deposit] Helper: word (the gluing cell's word) and gamma_rec (the designated-pair gluing gap gamma), imported by glue_product.py and
glue_k.py. Paper: "Irrational right triangles with finitely many perpendicular beams: the angle equations of a continued-fraction
class are matrix products" (the gluing note, in preparation). Research name: probes/s1106_gluing_profile.py, copied verbatim
except imports (deposit names) and this paragraph; imported only (its main block, a research check with research paths, is not
run).

s1106 (user: is the gluing curve a trig function / Dirichlet kernel? full curve or one coefficient at a time?).
Occupation vectors of the gluing word: A[(k1,b)] = signed count of hits i in [K+2, h-1] with (k1_i, k2_i/2) = (k1, b),
sign (-1)^i. Check (i) gamma rebuilt from the grouped short sum equals the recursion's gamma at finite alpha;
(ii) the vectors are affine in the varied digit (they are NOT: the support grows by one height per digit step);
(iii) the height profiles: flat plateaus on one-varied-digit rows (a Dirichlet kernel), humps on deeper words.
PRIOR ART: general_triangles.md §s972 (6) (first-passage boundary heights are Dirichlet kernels D_k(alpha)); FPA §4.1 (F) kernel
b_J = 2 cot(alpha) sum sin(l eps); beamcorr eq:ST; §s1106 (2). DATA: none stored (printed). Exploratory, not pre-registered."""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import math
from fractions import Fraction as Fr
from collections import Counter
import lift_check as L
from e2_digit_poly import G_of
from lift_shapes import shape_of
from strip_lift import ks

def word(K, dg):
    G = G_of(K, dg); q = G.denominator
    op, fans, shape = shape_of(G); chk = L.check(str(G), shape, 2 * G); gf = chk['glue_fan'][0]
    tl = chk['ends'][gf]['tight_lo']; h = q // 2 - (K + 1) * (K + 2)
    eps = -1 if tl[1].endswith('>-1') else 1
    return G, h, eps, [(w[2], w[3]) for w in ks(L.expand(shape[gf]))]

def gamma_rec(K, G, h, eps, W, alpha):
    e = 2 * float(G); P = [0.0]
    for (k1, k2) in W:
        P.append(-P[-1] + 2 / math.tan(alpha) * math.sin((k1 * e + k2) * alpha))
    sO = (-1) ** K * P[K + 1]
    k1, k2 = W[h - 1]; psi = (k1 * e + k2) * alpha
    sA = (-1) ** h * (eps * math.cos(psi) - (P[h] - P[h - 1]) / 2)
    return sA - sO

def occ(K, h, W):
    C = Counter()
    for i in range(K + 2, h):
        k1, k2 = W[i - 1]; C[(k1, k2)] += (-1) ** i
    return C

def gamma_short(K, G, h, eps, W, alpha):
    e = 2 * float(G); C = occ(K, h, W); ct = 1 / math.tan(alpha)
    S = sum(c * 2 * ct * math.sin((k1 * e + k2) * alpha) for (k1, k2), c in C.items())
    k1, k2 = W[h - 1]; x = k1 * e + k2
    return (-1) ** h * (-1) * S + (-1) ** h * (eps * math.cos(x * alpha) - ct * math.sin(x * alpha)), len(C)

if __name__ == '__main__':
    for K, dg in [(-1, [2, 4, 1, 5]), (0, [1, 4, 2]), (1, [3, 2, 6])]:
        G, h, eps, W = word(K, dg)
        for a in (0.05, 0.2):
            g1 = gamma_rec(K, G, h, eps, W, a); g2, nf = gamma_short(K, G, h, eps, W, a)
            print(f'K={K} {dg} alpha={a}: rec={g1:.12f} short={g2:.12f} distinct freqs={nf} hits={h}')
    print('affine in the digit?')
    for K, tpl, ks_ in [(-1, lambda k: [1, 4, k, 1], range(1, 8)), (-1, lambda k: [k, 4, 1, 1], range(1, 8)),
                        (-1, lambda k: [2, 4, 1, k], range(1, 30, 4)), (0, lambda k: [1, k, 2], range(2, 16, 2)), (1, lambda k: [3, 2, k], range(2, 16, 2))]:
        vs = [occ(K, word(K, tpl(k))[1], word(K, tpl(k))[3]) for k in ks_]
        keys = set().union(*vs)
        aff = all(vs[j][key] - 2 * vs[j + 1][key] + vs[j + 2][key] == 0 for key in keys for j in range(len(vs) - 2))
        print(f'  K={K} {tpl("k")}: affine={aff}, support sizes {[len(v) for v in vs]}')

    print('profiles (k1, b=k2/2): count')
    for K, tpl, ks_ in [(-1, lambda k: [1, 4, k, 1], [3, 4, 5]), (0, lambda k: [1, k, 2], [6, 8, 10]), (-1, lambda k: [k, 1], [4, 5, 6])]:
        for k in ks_:
            G, h, eps, W = word(K, tpl(k)); C = occ(K, h, W)
            row = '  '.join(f'{k1}:{k2//2}:{C[(k1,k2)]:+d}' for (k1, k2) in sorted(C, key=lambda t: (t[0], t[1])) if C[(k1, k2)])
            print(f'  K={K} {tpl(k)}  {row}')

    print('deeper words: paired profile c_b := A(0,b) = -A(1,b)?')
    for K, dg in [(-1, [2, 4, 1, 5]), (-1, [2, 4, 1, 9]), (-1, [2, 8, 3, 1]), (-1, [1, 4, 1, 4, 1, 1]), (-1, [1, 4, 1, 4, 2, 1])]:
        G, h, eps, W = word(K, dg); C = occ(K, h, W)
        H = max(k2 // 2 for (k1, k2) in C)
        print(f'  {dg} q={G.denominator}: A(0,b) =', [C[(0, 2 * b)] for b in range(H + 1)], ' A(1,b) =', [C[(1, 2 * b)] for b in range(H + 1)],
              ' other:', {k: v for k, v in C.items() if k[0] not in (0, 1) and v})
