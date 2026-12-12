"""[Deposit] Library: ralston_cell, imported at module level by window_engine.py (not otherwise used here). Paper II: "The limit map of
perpendicular beams in right triangles II: rooms and the Aaronson--Keane walk". Research name: probes/s1035_tail_induced.py,
copied verbatim except imports (deposit names), paths (data/ and figs/ under tg_limit_map/; no copy into the paper's source tree)
and this paragraph. Run through run_all.py.

s1035 — the INDUCED door tail system (b = -1, row 0) as an exact piece pusher; derivation in probes/s1035_door_rred.py docstring.
ralston_cell(x, l2): psi's bottom block [0,1] (rescaled), Ralston from (0,1,-1,L) with l2 = L mod 2.  pieces(c): exact itinerary cells of
the launch Y in [0,2]: (Ylo, Yhi, outcome, n_plus, n_minus, n_block, wraps<=0)."""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import math
from fractions import Fraction as Fr

def ralston_cell(x, l2):
    """cell (lo, hi) of psi's bottom block [0,1] containing x (rescaled), Ralston from the state after the unit rungs: lam=1, l=L,
    l2 = L mod 2.  mirrors s995_door_rows.cell from (P,Q,o,l) = (0,1,-1,L) after the first remainder step."""
    P, Q, o, l = Fr(0), Fr(1), -1, None
    if l2 == 0: return ('open', P, Q)
    if l2 > 1: o, l = 1, 2 - l2
    else: l = l2
    while True:
        top = P + l if o > 0 else Q - l
        lo, hi = (P, top) if o > 0 else (top, Q)
        if lo < x < hi: return ('cell', lo, hi)
        if x == top: return ('end',)
        P, Q = (top, Q) if o > 0 else (P, top)
        lam = Q - P
        n = math.floor(l / (2 * lam)); l2b = l - 2 * n * lam
        if l2b == 0: return ('open', P, Q)
        if l2b > lam: o, l = -o, 2 * lam - l2b
        else: l = l2b

def pieces(c, cap=20000, Ylo=Fr(0), Yhi=Fr(2), blockpar=None):
    l2 = c % 2 if blockpar is None else blockpar(c) % 2; out = []   # blockpar: decoupling experiments only (s1035 test 2)
    # piece: (Ya, Yb, A, s, j, np, nm, nb): q = A + s*Y  (s = +-1), level j
    A0 = 2 - c; stack = []
    # q0 = (2 - Y - c) mod 6 : split at the mod-6 wrap
    def norm(Ya, Yb, A, s):
        qa, qb = A + s * Ya, A + s * Yb
        lo = min(qa, qb); k = (lo // 6); A2 = A - 6 * k
        qa, qb = A2 + s * Ya, A2 + s * Yb; hi = max(qa, qb)
        if hi > 6:
            Ycut = (6 - A2) / s
            P1 = (min(Ya, Ycut), max(Ya, Ycut)); P2 = (min(Ycut, Yb), max(Ycut, Yb))
            out = []
            for a, b in (P1, P2):
                m = (A2 + s * (a + b) / 2) >= 6
                out.append((a, b, A2 - 6 * m, s, int(k) + int(m)))
            return out
        return [(Ya, Yb, A2, s, int(k))]
    for Ya, Yb, A, s, w in norm(Ylo, Yhi, A0, -1): stack.append((Ya, Yb, A, s, 0, 0, 0, 0, w))
    while stack:
        Ya, Yb, A, s, j, npl, nm, nb, w = stack.pop()
        if npl + nm + nb > cap: out.append((Ya, Yb, 'cap', npl, nm, nb, w)); continue
        qa, qb = sorted((A + s * Ya, A + s * Yb))
        cuts = [Fr(3)] + ([Fr(4)] if j == 0 else [])
        cut = next((x for x in cuts if qa < x < qb), None)
        if cut is not None:
            Yc = (cut - A) / s; stack += [(min(Ya, Yc), max(Ya, Yc), A, s, j, npl, nm, nb, w), (min(Yc, Yb), max(Yc, Yb), A, s, j, npl, nm, nb, w)]; continue
        if j == 0 and qa >= 3:
            if qa >= 4: out.append((Ya, Yb, 'fold', npl, nm, nb, w)); continue
            # block: x = 2 - q in [0,1) ... x = 6 - q - 2 = 4 - q
            xa, xb = 4 - qb, 4 - qa
            if l2 == 0: out.append((Ya, Yb, 'open', npl, nm, nb, w)); continue
            xm = (xa + xb) / 2; r = ralston_cell(xm, l2)
            # find the cell containing the left part: bisect
            while not (r[0] == 'cell' and r[1] <= xa):
                if r[0] == 'cell': xm = (xa + r[1]) / 2
                else: xm = (xa + xm) / 2
                r = ralston_cell(xm, l2)
                if r[0] == 'open' and r[1] <= xa: break
            if r[2] < xb:                                   # split at the cell's (or the open cell's) right end
                qc = 4 - r[2]; Yc = (qc - A) / s
                stack += [(min(Ya, Yc), max(Ya, Yc), A, s, j, npl, nm, nb, w), (min(Yc, Yb), max(Yc, Yb), A, s, j, npl, nm, nb, w)]; continue
            if r[0] == 'open': out.append((Ya, Yb, 'open', npl, nm, nb, w)); continue
            # q -> 2 + (a + b - (4 - q)) - c = q + a + b - 2 - c
            A2 = A + r[1] + r[2] - 2 - c
            for P in norm(Ya, Yb, A2, s): stack.append(P[:4] + (j, npl, nm, nb + 1, w + P[4]))
            continue
        if qb <= 3: j2, npl2, nm2 = j + 1, npl + 1, nm
        else: j2, npl2, nm2 = j - 1, npl, nm + 1
        for P in norm(Ya, Yb, A - c, s): stack.append(P[:4] + (j2, npl2, nm2, nb, w + P[4]))
    return sorted(out)
