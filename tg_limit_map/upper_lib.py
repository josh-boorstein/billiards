"""[Deposit] Helper of upper_census.py: the exact T_G walks (vectorised over atoms), the room normal form, the panel bounds. Paper III: "The
limit map of perpendicular beams in right triangles III: one continued-fraction rule for the staying finite points on the bottom
strip of every scale". Research name: data/scratch/s1004/audit_b/lib_b.py, copied verbatim except imports (deposit names), paths
(data/ and figs/ under tg_limit_map/) and this paragraph.

s1004b audit — independent exact helpers for §s1004b ([NF-K], [W-CF]_K, [INRANGE-4Q]).

Nothing from probes/s1004b_panels.py (rooms, phi_cells, nf_point, nf_walk) is used for a tested object.
  tg_pt     : exact T_G orbit (integer units 1/N), returns (outcome, m, g, maxlevel, steps); outcome 'fold' / 'climb' (|m| >= L) / 'cap'.
  tg_vec    : numpy lockstep T_G over all s-atom centres of size 1/(R q) (int64, units 1/(4Rq)), per-atom outcome.
  phiK      : [NF-K]'s Phi pointwise, from the previous auditor's DIRECT AK simulation (audit/lib.ak_ret), charts AS WRITTEN in §s1004b (2).
  nfK       : [NF-K] walk from a launch s: predicted outcome AND the exact T_G height at the stopping step (fold: level 1, g = 1/2 - B - v;
              climb: first arrival at level K+3, g = 1/2 - v - (3K+8)G), derived by hand from (1) (audit note).
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import sys, os, math
import numpy as np
from fractions import Fraction as Fr
from ak_lib import ak_ret, cf, coprime  # previous auditor's independent code (direct AK simulation)

H = Fr(1, 2)


def panel(K):
    return Fr(1, 2 * (K + 2) * (K + 3)), Fr(1, 2 * (K + 1) * (K + 2))


def tg_pt(G, s, L, cap):
    """exact T_G leg orbit from (0, s/2). stop: fold test, or |m| >= L ('climb'). returns (out, m, g, maxlev, steps)."""
    p, q = G.numerator, G.denominator
    N = 4 * q * s.denominator
    Gi = p * (N // q); g = s.numerator * (N // (2 * s.denominator)); hN = N // 2
    m = mx = 0
    for k in range(cap):
        mp = m + (1 if g > 0 else -1)
        c = mp * Gi + N * ((g - mp * Gi + hN) // N)
        g -= 2 * c; m = mp; mx = max(mx, abs(m))
        if abs(m) >= L: return 'climb', m, Fr(g, N), mx, k + 1
        if abs(m) == 1 and m == -(1 if g > 0 else -1) and abs(g) < hN: return 'fold', m, Fr(g, N), mx, k + 1
    return 'cap', m, Fr(g, N), mx, cap


def tg_vec(G, L, cap, R=1, smin=Fr(0), stop_on_nonfold=False):
    """all s-atom centres s = (2k+1)/(2Rq) in (smin, 1). returns dict(out=array codes 0 run/1 fold/2 climb/3 cap, maxlev, s list)."""
    p, q = G.numerator, G.denominator
    N = 4 * R * q                                   # g = s/2 = (2k+1)/(4Rq)
    Gi = p * 4 * R; hN = N // 2
    ks = np.arange(R * q, dtype=np.int64)
    sv = (2 * ks + 1)
    keep = sv * smin.denominator > 2 * R * q * smin.numerator
    ks = ks[keep]
    g = (2 * ks + 1).astype(np.int64); m = np.zeros_like(g); mx = np.zeros_like(g)
    out = np.zeros_like(g); act = np.ones(len(g), bool)
    for it in range(cap):
        if not act.any(): break
        ga, ma = g[act], m[act]
        mp = ma + np.where(ga > 0, 1, -1)
        c = mp * Gi + N * np.floor_divide(ga - mp * Gi + hN, N)
        ga = ga - 2 * c
        g[act] = ga; m[act] = mp
        mx[act] = np.maximum(mx[act], np.abs(mp))
        idx = np.nonzero(act)[0]
        cl = np.abs(mp) >= L
        fo = (np.abs(mp) == 1) & (mp == -np.where(ga > 0, 1, -1)) & (np.abs(ga) < hN)
        out[idx[cl]] = 2; out[idx[fo & ~cl]] = 1
        act[idx[cl | fo]] = False
        if stop_on_nonfold and cl.any(): break
    if not (stop_on_nonfold and (out == 2).any()): out[act] = 3
    return dict(out=out, maxlev=mx, ks=ks, N=N)


def blocks(G, K):
    """[(j, S_j, G_j)] j = K+1..0, S_j = sum_{i>j} G_i."""
    out, S = [], Fr(0)
    for j in range(K + 1, -1, -1):
        Gj = (2 * j + 1) * G; out.append((j, S, Gj)); S += Gj
    return out, S


def phiK(G, K, u):
    """Phi(u) per §s1004b (2): block j = [S_j, S_j + G_j], chart t_j = 1 - (u - S_j)/G_j, A({1/(2G_j)}) cell reflection.
    landing t' = 2 u_last (AK last point), v = S_j + G_j (1 - t'). returns (v, j) or ('open', j)."""
    bl, B = blocks(G, K)
    for j, S, Gj in bl:
        if S < u < S + Gj:
            t = 1 - (u - S) / Gj
            r = ak_ret(1 / (2 * Gj), 1 - t / 2)
            if r is None: return 'open', j
            return S + Gj * (1 - 2 * r[1]), j
    raise ValueError('u on a block seam or outside [0, B]')


def nfK(G, K, s, cap=100000):
    """[NF-K] walk from launch s. returns (outcome, predicted exact g at the stop, nphi, blocks used)."""
    B = (K + 2) ** 2 * G; c1 = H - (K + 2) * G
    if s <= 2 * (K + 1) * (K + 2) * G: return 'ladder', None, 0, []
    u = s / 2 + H - B
    if u >= B: return 'fold0', H - B - (1 - u), 0, []          # y = u >= B folds down the chain: g = y - B - 1/2
    used = []
    for k in range(cap):
        v, j = phiK(G, K, u); used.append(j)
        if v == 'open': return 'open', None, k + 1, used
        if v < c1: return 'climb', H - v - (3 * K + 8) * G, k + 1, used
        if v <= 1 - B: return 'fold', H - B - v, k + 1, used
        u = 1 - v
    return 'cap', None, cap, used


def wcfK(G, K):
    """[W-CF]_K digit rule on the CANONICAL CF of 1/(2G) = [(K+2)(K+3)-1; a1..an]."""
    c = cf(1 / (2 * G)); assert c[0] == K * K + 5 * K + 5, (G, c)
    a = c[1:]; n = len(a)
    return n % 2 == 1 and a[0] % 2 == 1 and all(x % 2 == 0 for x in a[1:])
