"""[Deposit] CNT, Remark rem:countexc and Section 6 item 1 (the cells at cos 2alpha = y_k, k <= 12, two counts; the periodic
interval; the controls at seven generic angles); also the library (the map F, the cut count, the trapped set) of every other CNT
script. Run by run_count.py. Paper: CNT = "Perpendicular beams in right triangles: for all but countably many acute angles between
pi/(2m + 2) and pi/(2m + 1), exactly m beams stay in the first pair of levels" (in preparation).
Research name: probes/s1171_countexc.py, copied verbatim except the import of _setup and this paragraph.

s1171 keeper: tgcount Remark `rem:countexc` (the exceptions to Theorem `thm:count`), in the paper's own map F.

What it checks, at cos(2 alpha) = y_k, the positive root of k(8y^3 + 8y^2 - 6y - 4) + (4y^2 - 2y - 1), k = 1..K:
  (a) m = 4 and e in (1, 2) (alpha = pi/(2m + e));
  (b) the number of cells of the staying part, two independent ways:
      CUTS -- the interior cuts whose backward F-orbit reaches the interior of I = (u_m, u_0) x {O} are the cell
              boundaries (Proposition `prop:cutcount` (ii)); cells = #boundaries + 1;
      GRID -- N launches s in (u_m, u_0), forward F-orbit until the return to I (cap), runs of equal window words;
  (c) the trapped set: launch-free points of the stages D = L x {O, E} (Lemma `lem:F`), its F-period and measure.
Control: generic e (1.4, 1.6 at m = 4; m = 1, 2, 3, 5, 6; m = 1, 2 added s1171) must give m cells, no trapped set.

F (Lemma `lem:F`), u_n = sin((2n+1) alpha)/sin(alpha), v_n = u_{n-1} + u_n, j = floor(m/2), H_c = floor((m-1)/2):
  stage O: p in O_h = (u_{m-h}, u_{m-h-1}), h <= H_c  ->  (v_{m-h} - p, E)
  stage E: p in E_h = (u_{h-1}, u_h), 1 <= h <= j    ->  (v_h - p, O);   p in (u_m, u_0) -> (p, O)  [the return]
Precision: mpmath, 40 digits (the y_k are algebraic, so coincidences are possible; tolerance 1e-25).
A re-measurement of a printed MEASURED remark, in the paper's own coordinates.
PRIOR ART: cf_width_laws.md §s680b (the G_n family, first pair, period 6n + 2, fan model, n <= 29 exact); audits/s766_audit_tg.md
  K6 (n_1 = 2, kappa = 2 at G_1..G_5, own propagator); tex/mirror_A §5.3 (cylinder certified exactly, n <= 8) -> agrees, extends
  the count to k <= 12 in tgcount's F.
DATA: data_index.py --grep "6n" / "trapped" -> no stored cell/centre field for the G_n cylinders (one unrelated hit).
Output: data/s1171_countexc.json.  Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1171_countexc.py
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import json
import sys

import mpmath as mp

mp.mp.dps = 40
TOL = mp.mpf('1e-25')


class System:
    def __init__(self, m, alpha):
        self.m, self.alpha = m, alpha
        self.j, self.Hc = m // 2, (m - 1) // 2
        s = mp.sin(alpha)
        self.u = {n: mp.sin((2 * n + 1) * alpha) / s for n in range(-1, m + 1)}
        self.v = {n: self.u[n - 1] + self.u[n] for n in range(1, m + 1)}
        u, j, Hc = self.u, self.j, self.Hc
        self.O = [(u[m - h], u[m - h - 1], self.v[m - h]) for h in range(Hc + 1)]       # (lo, hi, centre)
        self.E = [(u[h - 1], u[h], self.v[h]) for h in range(1, j + 1)]
        self.lo, self.hi = u[m], u[j]
        self.ocuts = [u[n] for n in range(j + 1, m)]
        self.ecuts = [u[n] for n in range(0, j)]

    def _win(self, wins, p):
        for i, (a, b, c) in enumerate(wins):
            if a + TOL < p < b - TOL:
                return i, c
        return None, None

    def F(self, p, st):
        """One step; returns (p', st', label) or None on a partition point."""
        if st == 'O':
            i, c = self._win(self.O, p)
            return None if i is None else (c - p, 'E', ('O', i))
        if self.u[self.m] + TOL < p < self.u[0] - TOL:
            return (p, 'O', ('R',))
        i, c = self._win(self.E, p)
        return None if i is None else (c - p, 'O', ('E', i + 1))

    def Finv(self, q, st):
        """Inverse step (each piece is a reflection of a window onto itself)."""
        if st == 'E':                                   # came from stage O, reflected in an O-window containing q
            i, c = self._win(self.O, q)
            return None if i is None else (c - q, 'O')
        if self.u[self.m] + TOL < q < self.u[0] - TOL:  # came from the return rule
            return (q, 'E')
        i, c = self._win(self.E, q)
        return None if i is None else (c - q, 'E')

    def in_I(self, p, st):
        return st == 'O' and self.u[self.m] + TOL < p < self.u[0] - TOL


def cut_count(S, cap=200000):
    """Backward orbit of each interior cut (O-cuts at stage O, E-cuts at stage E)."""
    out = []
    for z, st in [(z, 'O') for z in S.ocuts] + [(z, 'E') for z in S.ecuts]:
        q, s, fate, n = z, st, 'cap', 0
        for n in range(1, cap + 1):
            r = S.Finv(q, s)
            if r is None:
                fate = 'partition point'
                break
            q, s = r
            if S.in_I(q, s):
                fate = 'boundary'
                break
            if s == st and abs(q - z) < TOL:
                fate = 'periodic'
                break
        out.append({'cut': float(z), 'stage': st, 'fate': fate, 'steps': n})
    nb = sum(o['fate'] == 'boundary' for o in out)
    return nb + 1, out


def grid_count(S, N, cap=20000):
    runs, prev, trapped = 0, object(), 0
    for i in range(N):
        s = S.u[S.m] + (S.u[0] - S.u[S.m]) * (i + mp.mpf('0.5')) / N
        p, st, word = s, 'O', []
        for _ in range(cap):
            r = S.F(p, st)
            if r is None:
                word = None
                break
            p, st, lab = r
            word.append(lab)
            if lab == ('R',):
                break
        else:
            trapped += 1
            word = 'trapped'
        key = tuple(word) if isinstance(word, list) else word
        if key != prev and isinstance(word, list):     # a cell = a run of equal returning words
            runs += 1
        prev = key
    return runs, trapped


def trapped_set(S, N=1000, cap=3000):
    """Points of L x {O} not on a launch trajectory: run F BACKWARDS; a point of a launch trajectory reaches I."""
    bad = []
    for i in range(N):
        p0 = S.lo + (S.hi - S.lo) * (i + mp.mpf('0.5')) / N
        q, s, hit = p0, 'O', False
        for _ in range(cap):
            if S.in_I(q, s):
                hit = True
                break
            r = S.Finv(q, s)
            if r is None:
                hit = True       # a partition point: measure zero, count it as covered
                break
            q, s = r
            if s == 'O' and abs(q - p0) < TOL:      # backward-periodic: never reaches I
                break
        if not hit:
            bad.append(p0)
    res = {'O_fraction_trapped': len(bad) / N}
    if bad:
        p, st, n = bad[len(bad) // 2], 'O', 0
        p0 = p
        while True:
            r = S.F(p, st)
            n += 1
            p, st, _ = r
            if st == 'O' and abs(p - p0) < TOL:
                break
            if n > 100000:
                n = None
                break
        res['period'] = n
        res['O_measure_trapped'] = float(len(bad) / N * (S.hi - S.lo))
    return res


def y_k(k):
    roots = mp.polyroots([8 * k, 8 * k + 4, -6 * k - 2, -4 * k - 1], maxsteps=200, extraprec=200)
    return max(mp.re(r) for r in roots if abs(mp.im(r)) < mp.mpf('1e-30') and mp.re(r) > 0)


def run(K=8, N=2000):
    rows = []
    for k in range(1, K + 1):
        y = y_k(k)
        alpha = mp.acos(y) / 2
        x = mp.pi / alpha
        m = int(mp.floor((x - 1) / 2))   # e = x - 2m in (1, 2)
        e = x - 2 * m
        S = System(m, alpha)
        cells, cuts = cut_count(S)
        g, tr = grid_count(S, N)
        T = trapped_set(S)
        rows.append({'k': k, 'y': float(y), 'm': m, 'e': float(e), 'cells_cuts': cells,
                     'cells_grid_runs': g, 'grid_trapped_launches': tr, 'cuts': cuts, **T,
                     'period_predicted': 6 * k + 2})
        print(f"k={k} m={m} e={float(e):.6f}  cells: cuts {cells}, grid runs {g} (trapped launches {tr})  "
              f"trapped O-fraction {T['O_fraction_trapped']:.4f} period {T.get('period')} (6k+2 = {6*k+2})",
              flush=True)
    ctrl = []
    for m, e in [(1, '1.41'), (2, '1.6'), (4, '1.4'), (4, '1.6'), (3, '1.37'), (5, '1.21'), (6, '1.83')]:
        alpha = mp.pi / (2 * m + mp.mpf(e))
        S = System(m, alpha)
        cells, cuts = cut_count(S)
        g, tr = grid_count(S, N)
        T = trapped_set(S)
        ctrl.append({'m': m, 'e': float(e), 'cells_cuts': cells, 'cells_grid_runs': g,
                     'grid_trapped_launches': tr, **T})
        print(f"control m={m} e={e}: cells cuts {cells}, grid runs {g}, trapped O-fraction "
              f"{T['O_fraction_trapped']:.4f}", flush=True)
    with open('data/s1171_countexc.json', 'w') as f:
        json.dump({'rows': rows, 'controls': ctrl, 'N_grid': N, 'dps': mp.mp.dps}, f, indent=1)


if __name__ == '__main__':
    run(K=int(sys.argv[1]) if len(sys.argv) > 1 else 8)
