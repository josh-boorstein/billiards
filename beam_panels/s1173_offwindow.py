"""[Deposit] TGT, Remark 9.6 (regions wholly off the limit e-window: RSRS, SSRSSR up to m = 15, RTRT up to 21; (RS)^5 0.0045 from a
window about 1e-6 wide). Run by run_tgt.py. Paper: TGT = "Perpendicular beams in right triangles: above G = 1/4, every staying
cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on" (in preparation).
Research name: probes/s1173_offwindow.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any) and this paragraph.

s1173 keeper (tgt deposit): near the threshold a tree region can lie wholly off the e-window of its limit cell.

Supports tgt (tex/tgt/tgt.tex) Remark rem:offwindow: "the region can lie wholly off the e-window of the limit cell: RSRS and SSRSSR
up to m = 15, RTRT up to 21, against thresholds 6, 6, 10; at its threshold the region of (RS)^5 sits 0.0045 in e from a limit window
about 10^-6 wide". Ledger home: general_triangles.md §s1149 (1) (the RSRS m = 15 correction ↓s1168) and §s1129 (0).
Research source: data/scratch/s1168/offwindow.py (s1168, stdout only; same words, grids and functions); the (RS)^5 line was read off
the record data/s1129_tree_threshold.json (row W = RSRSRSRSRS) and is recomputed here for the one word.

PRE-REGISTERED (s1173, promotion of a scratch run). (1) For W in RSRS, SSRSSR, RTRT the panel-m e-window of the [TREE-CELL] region
(s1156_tgt_examples.edges on a 20 000-point e-grid with bisection, tree_width = the closed form of Theorem thm:cell) is disjoint from
the limit window (m = 1e5) for m = 2H + 2 .. M and meets it at M + 1, with M = 15, 15, 21 (s1168's re-measurement; the older keeper
record data/s1149_mesh.json reads 16, 17, 21 off a 1/4000 grid). Thresholds 2H + 2 = 6, 6, 10. (2) (RS)^5 (H = 5): its threshold
m* = 2H + 2 = 12 (s1129_tree_threshold.first_m, the iterated zoom); the limit window is its T_G Farey e-edge (989/780, 1713/1351),
exact, width 9.49e-7 (printed "about 10^-6"); the panel-12 region's e-support (bisected around the widest slice) lies below it, its
upper end 0.0045 from the window's lower end.
Could come out otherwise: a region meeting the limit window at the threshold (every word with M < 2H + 2), or (RS)^5's region inside
its limit window.
CONTROL (added s1173): the same test on RT and TT (H = 2), whose regions MEET the limit window from the threshold m = 6 on (Figure
fig:regions draws RT at m = 6), must report "never wholly off" -- the disjointness test is not vacuous.
PRIOR ART: general_triangles.md §s1149 (1) and §s1129 (0) (these figures); probes/s1168_fig_regions.py control (iii) asserts RSRS's
  m = 15/16 switch only; rulings.py --grep "wholly off" -> [NCYL-793] (the bridge certifies a tree cell only from m = 16-281).
DATA: data/s1149_mesh.json (m_same, the coarse-grid version), data/s1129_tree_threshold.json (the (RS)^5 row) -> reproduced here.
Output: data/s1173_offwindow.json.  Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1173_offwindow.py   (~30 s)
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import contextlib
import io
import json
from fractions import Fraction as Fr

import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    from s1156_tgt_examples import edges, tree_width
    import s1129_tree_threshold as tt
    from s1125_rung_levels import to_word

OUT = 'data/s1173_offwindow.json'
H = lambda w: sum(c in 'RT' for c in w)


def off_run(W, mmax, N=20000):
    lim, *_ = edges(tree_width(W, 100000), 1, 2, N=N); L = [x for x, _ in lim]
    rows = []; last_off = None; first_on = None
    for m in range(2 * H(W) + 2, mmax + 1):
        ed, *_ = edges(tree_width(W, m), 1, 2, N=N)
        if len(ed) < 2:
            rows.append(dict(m=m, edges=[x for x, _ in ed])); continue
        a, b = ed[0][0], ed[-1][0]; ov = min(b, L[-1]) - max(a, L[0])
        rows.append(dict(m=m, window=(a, b), overlap=ov))
        if ov <= 0 and first_on is None:
            last_off = m
        elif ov > 0 and first_on is None:
            first_on = m
    return dict(W=W, threshold=2 * H(W) + 2, limit=L, last_off=last_off, first_on=first_on, rows=rows)


def farey_edge(W):
    """tt.edge_e in exact arithmetic: theta Farey interval -> X = 1 + theta -> e = 2 - 1/X."""
    a, b, c, d = 0, 1, 1, 1
    for Lt in reversed(W):
        (p, q), (r, s) = tt.M3[Lt]; a, b, c, d = p * a + q * b, r * a + s * b, p * c + q * d, r * c + s * d
    return sorted((2 - 1 / (1 + Fr(a, b)), 2 - 1 / (1 + Fr(c, d))))


def rs5():
    W = 'RS' * 5; tk = tt.tokword(W); Wd = to_word(tt.letters(tk)); adm = 2 * tt.h_top(tk) + 2
    ms, b = tt.first_m(Wd, adm + 2, mstart=adm - 1)
    w0, e0, _ = b
    alive = lambda e: tt.widths(Wd, np.array([e]), ms)[0][0] > 0

    def bis(x, y):                                     # alive at x, dead at y
        for _ in range(80):
            c = (x + y) / 2; (x, y) = (c, y) if alive(c) else (x, c)
        return x
    step = 1e-5
    up = e0
    while alive(up + step):
        up += step
    dn = e0
    while alive(dn - step):
        dn -= step
    sup = (bis(dn, dn - step), bis(up, up + step))
    lo, hi = farey_edge(W)
    return dict(W=W, H=H(W), m_adm=adm, m_star=ms, e_star=e0, w_star=w0, support=sup, limit=(str(lo), str(hi)),
                limit_float=(float(lo), float(hi)), limit_width=float(hi - lo), gap=float(lo) - sup[1])


if __name__ == '__main__':
    out = dict(words=[], control=[])
    for W, M in (('RSRS', 15), ('SSRSSR', 15), ('RTRT', 21)):
        r = off_run(W, M + 3); out['words'].append(r)
        print(f"{W}: threshold {r['threshold']}, limit window ({r['limit'][0]:.7f}, {r['limit'][-1]:.7f}); region wholly off the "
              f"limit window for m = {r['threshold']}..{r['last_off']}, meets it from m = {r['first_on']}", flush=True)
    for W in ('RT', 'TT'):
        r = off_run(W, 2 * H(W) + 6); out['control'].append(r)
        print(f"CONTROL {W}: threshold {r['threshold']}; wholly off up to {r['last_off']} (None = never), meets it from "
              f"m = {r['first_on']}", flush=True)
    z = rs5(); out['rs5'] = z
    print(f"(RS)^5: H = {z['H']}, threshold m* = {z['m_star']} (= 2H + 2: {z['m_star'] == 2 * z['H'] + 2}); region at m* has e in "
          f"({z['support'][0]:.8f}, {z['support'][1]:.8f}); limit window ({z['limit'][0]}, {z['limit'][1]}) = "
          f"({z['limit_float'][0]:.10f}, {z['limit_float'][1]:.10f}), width {z['limit_width']:.3e}; distance {z['gap']:.5f}")
    ok = ([r['last_off'] for r in out['words']] == [15, 15, 21] and [r['first_on'] for r in out['words']] == [16, 16, 22]
          and [r['threshold'] for r in out['words']] == [6, 6, 10] and all(r['last_off'] is None for r in out['control'])
          and z['m_star'] == 12 and z['gap'] > 0)
    out['all_ok'] = bool(ok)
    json.dump(out, open(OUT, 'w'), indent=1, default=str)
    print(f"{'ALL OK' if ok else 'SOME CHECK FAILED'} -> {OUT}")
