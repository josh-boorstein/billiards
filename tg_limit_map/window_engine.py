"""[Deposit] Library: ak_cells, the first-return partition A(theta) of the Aaronson--Keane walk by Ralston's recursion, imported by
fig_window.py, fig_blocks.py and fig_uaxis.py. Paper II: "The limit map of perpendicular beams in right triangles II: rooms and
the Aaronson--Keane walk". Research name: probes/s1037_window_engine.py, copied verbatim except imports (deposit names), paths
(data/ and figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1037 — the WINDOW-SYSTEM step engine (s1036 scratch closure.py, verbatim) ⊕ the door tail S(c) as a window system (s1036
scratch door_win.py, with control shifts lsh/rsh added).  Moved out of scratch so keepers can import it (s1037_door_defect).
Validated in s1036: induced fate = original fate, 0 bad (G1, [WIN-SADIC], door); S(c) fate = probes/s1035_tail_induced.py 500/500.
Window system: state v in [0,1) BEFORE Phi (the A(theta) in-cell reflection), then partner P (exit, or isometry to a state);
launch L maps the launch coordinate to a state or an exit.  induce(th, P, L) = first return to N (complement of the (R2) rung)."""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import sys, random, collections
sys.setrecursionlimit(100000)
from fractions import Fraction as Fr
H = Fr(1, 2)

def ak_cells(th):
    if th == 0: return [(Fr(0), Fr(1), 'open')]
    if th == H: return [(Fr(0), Fr(1), 'c')]
    if th > H: return sorted((1 - b, 1 - a, k) for a, b, k in ak_cells(1 - th))
    tp = th / (1 - 2 * th); tp -= int(tp)
    return [(Fr(0), 2 * th, 'c')] + [(2 * th + (1 - 2 * th) * a, 2 * th + (1 - 2 * th) * b, k) for a, b, k in ak_cells(tp)]

def frac(x): return x - (x.numerator // x.denominator)

def stepdata(th):
    """C0, N, psi (a, b) with psi(v) = a v + b mapping N onto (0,1), theta', reflection centre on C0 (Phi = 2 th - v)."""
    if th < H:
        c0, N = (Fr(0), 2 * th), (2 * th, Fr(1)); s = 1 - 2 * th
        return c0, N, (1 / s, -2 * th / s), frac(th / s)
    tb = 1 - th; s = 1 - 2 * tb
    return (s, Fr(1)), (Fr(0), s), (-1 / s, Fr(1)), frac(tb / s)

def comp(f, g):  # f∘g, maps (a, b)
    return (f[0] * g[0], f[0] * g[1] + f[1])

def inv(f): return (1 / f[0], -f[1] / f[0])

def img(m, lo, hi):
    a, b = m[0] * lo + m[1], m[0] * hi + m[1]
    return (a, b) if a < b else (b, a)

def pre(m, y):  # x with m(x) = y
    return (y - m[1]) / m[0]

def split_by(lo, hi, m, cuts):
    """split x in (lo,hi) so that m(x) does not cross any cut; yields (xlo, xhi)."""
    ylo, yhi = img(m, lo, hi)
    xs = sorted({lo, hi} | {pre(m, c) for c in cuts if ylo < c < yhi})
    for a, b in zip(xs, xs[1:]): yield a, b

def lookup(P, y):
    for lo, hi, tag in P:
        if lo < y < hi: return tag
    raise ValueError(f'no piece at {y}')

def induce(th, P, L, cap=100000):
    """returns (theta', P', L') — P' on (0,1) in psi coords; L' keeps the launch coordinate."""
    c0, N, psi, thp = stepdata(th)
    phi = (Fr(-1), 2 * th)
    Pcuts = sorted({lo for lo, hi, t in P} | {hi for lo, hi, t in P})
    out = []
    def run(xlo, xhi, m, stage, depth, sink):
        stack = [(xlo, xhi, m, stage, depth)]
        while stack:
            a, b, m, st, d = stack.pop()
            if d > cap: sink.append((a, b, ('exit', 'cap'))); continue
            if st == 'P':
                for u, v in split_by(a, b, m, Pcuts):
                    ymid = m[0] * (u + v) / 2 + m[1]
                    tag = lookup(P, ymid)
                    if tag[0] == 'exit': sink.append((u, v, tag))
                    else: stack.append((u, v, comp((tag[1], tag[2]), m), 'R', d))
            else:  # route a state before Phi
                for u, v in split_by(a, b, m, [c0[1] if c0[0] == 0 else c0[0]]):
                    ymid = m[0] * (u + v) / 2 + m[1]
                    if N[0] < ymid < N[1]: sink.append((u, v, ('map', comp(psi, m))))
                    else: stack.append((u, v, comp(phi, m), 'P', d + 1))
    # P' : source x' in (0,1) psi-coords; x = psi^{-1}(x'); x is after Phi_N
    raw = []
    pinv = inv(psi)
    run(Fr(0), Fr(1), pinv, 'P', 0, raw)
    Pn = [(lo, hi, ('iso',) + t[1] if t[0] == 'map' else t) for lo, hi, t in raw]
    # L': source = launch coordinate
    rawL = []
    for lo, hi, tag in L:
        if tag[0] == 'exit': rawL.append((lo, hi, tag)); continue
        run(lo, hi, (tag[1], tag[2]), 'R', 0, rawL)
    Ln = [(lo, hi, ('iso',) + t[1] if t[0] == 'map' else t) for lo, hi, t in rawL]
    return thp, merge(Pn), merge(Ln)

def merge(pcs):
    pcs = sorted(pcs)
    out = []
    for lo, hi, t in pcs:
        if out and out[-1][2] == t and out[-1][1] == lo: out[-1] = (out[-1][0], hi, t)
        else: out.append((lo, hi, t))
    return out

def fate(th, P, L, lam, cap=100000):
    """direct walk from launch parameter lam."""
    import bisect
    cells = ak_cells(th); los = [c[0] for c in cells]
    y = None
    for lo, hi, t in L:
        if lo < lam < hi:
            if t[0] == 'exit': return t[1]
            y = t[1] * lam + t[2]; break
    for _ in range(cap):
        i = bisect.bisect_right(los, y) - 1
        if i < 0 or not (cells[i][0] < y < cells[i][1]): return 'edge'
        a, b, k = cells[i]
        if k == 'open': return 'open'
        y = a + b - y
        t = lookup(P, y)
        if t[0] == 'exit': return t[1]
        y = t[1] * y + t[2]
    return 'cap'

def expand(th, P, L, depth=80, checks=0, rng=None):
    rows = []
    th0, P0, L0 = th, P, L
    for lev in range(depth):
        rows.append(dict(lev=lev, th=th, nP=len(P), nPiso=sum(1 for p in P if p[2][0] == 'iso'),
                         nL=len(L), nLiso=sum(1 for p in L if p[2][0] == 'iso')))
        if th == 0 or th == H: break
        th, P, L = induce(th, P, L)
        if checks and lev < 3:
            dom = [(lo, hi) for lo, hi, t in L0]
            for _ in range(checks):
                lo, hi = rng.choice(dom)
                lam = lo + (hi - lo) * Fr(rng.randrange(1, 10**6), 10**6)
                f0, f1 = fate(th0, P0, L0, lam), fate(th, P, L, lam)
                if f0 != f1 and 'cap' not in (f0, f1) and 'edge' not in (f0, f1):
                    rows[-1].setdefault('bad', []).append((str(lam), f0, f1))
    return rows

# ---------------- S(c) as a window system (s1036 door_win.py ⊕ control shifts) ----------------
from tail_induced import ralston_cell, pieces
def block_cells(l2):
    out = []
    def rec(lo, hi):
        if hi - lo <= 0: return
        for fr_ in (Fr(1, 2), Fr(1, 3), Fr(2, 7), Fr(5, 11), Fr(1, 13)):
            r = ralston_cell(lo + (hi - lo) * fr_, l2)
            if r[0] != 'end': break
        if r[0] in ('cell', 'open'):
            a, b = max(r[1], lo), min(r[2], hi)
            out.append((a, b, r[0])); rec(lo, a); rec(b, hi)
        else: raise RuntimeError
    rec(Fr(0), Fr(1)); return sorted(out)
def door_system(c, bpar=None, cap=100000, lsh=0, rsh=0):
    """lsh: launch shifted by lsh in w (control); rsh: block return shifted by rsh in w (control)."""
    th = frac(c / 6)
    l2 = (c if bpar is None else bpar) % 2
    BC = [] if l2 == 0 else block_cells(l2)
    bcuts = sorted({a for a, b, k in BC} | {b for a, b, k in BC})
    # push intervals: state 'W' = level-0 point in w (affine map of the source), resolve to 'v' (up) or exits
    def resolve(lo, hi, m, sink, tagger):
        stack = [(lo, hi, m, 0)]
        while stack:
            a, b, m, d = stack.pop()
            if d > cap: sink.append((a, b, ('exit', 'cap'))); continue
            # reduce mod 1: w = m(x); split at integers
            wlo, whi = img(m, a, b); k = wlo.numerator // wlo.denominator
            m = (m[0], m[1] - k); wlo, whi = wlo - k, whi - k
            if whi > 1:
                xc = pre(m, Fr(1)); stack += [(min(a, xc), max(a, xc), m, d), (min(xc, b), max(xc, b), m, d)]; continue
            cuts = [H, Fr(1, 3)] + [1 - (4 - y) / 6 for y in bcuts]     # w = 1/2 (up/down), w = 1/3 (q = 4), block ends
            sp = [pre(m, cc) for cc in cuts if wlo < cc < whi]
            if sp:
                xs = sorted({a, b} | set(sp))
                stack += [(u, v, m, d) for u, v in zip(xs, xs[1:])]; continue
            wm = m[0] * (a + b) / 2 + m[1]
            if wm >= H:                                    # up-start: v = 2(1 - w)
                sink.append((a, b, tagger(comp((Fr(-2), Fr(2)), m)))); continue
            q = 6 * (1 - wm)
            if q >= 4: sink.append((a, b, ('exit', 'fold'))); continue
            if l2 == 0: sink.append((a, b, ('exit', 'open'))); continue
            xb = 4 - q
            cell = next(cc for cc in BC if cc[0] < xb < cc[1])
            if cell[2] == 'open': sink.append((a, b, ('exit', 'open'))); continue
            # q' = q + a' + b' - 2 - c  ->  w' = 1 - q'/6 = w - (a' + b' - 2 - c)/6
            stack.append((a, b, (m[0], m[1] - (cell[0] + cell[1] - 2 - c) / 6 + rsh), d + 1))
    # partner: x (after Phi) -> w = theta - 1 + x/2
    raw = []; resolve(Fr(0), Fr(1), (H, th - 1), raw, lambda mm: ('iso', mm[0], mm[1]))
    P = merge(raw)
    # launch Y in [0,2]: q0 = 2 - Y - c  -> w0 = 1 - q0/6 = (4 + Y + c)/6
    rawL = []; resolve(Fr(0), Fr(2), (Fr(1, 6), (4 + c) / 6 + lsh), rawL, lambda mm: ('iso', mm[0], mm[1]))
    L = merge(rawL)
    return th, P, L
