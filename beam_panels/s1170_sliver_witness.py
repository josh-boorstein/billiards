"""[Deposit] TGT, the paragraph after Theorem 6.4 (partner regions of the words USR^k with #T(U) even). Run by run_tgt.py. Paper: TGT
= "Perpendicular beams in right triangles: above G = 1/4, every staying cell of the limit map has a closed-form region in each
panel, non-empty exactly from a threshold panel on" (in preparation).
Research name: probes/s1170_sliver_witness.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any) and this paragraph.

s1170 — tgt referee B B23 (user: option 2): the panel regions of the words U S R^k, #T(U) even, are NOT always empty.

CHECK, NOT PRE-REGISTERED: a witness for the remark after `thm:pthresh` in tex/tgt (the words Theorem pthresh leaves out).
The region is evaluated by the exact formula of `thm:partnercell` ([PARTNER-IET]; `pcell` of probes/s1140_partner_thresh.py),
and cross-checked against the billiard itself by propagation (probes/s1134_panel_coverage.census, the engine of App A's figures).

Items:
  (W1) for RS, RSR, RRS, TTS at m in {2H+3, 2H+4, 2H+8, 30}: the region is non-empty on a contiguous e-interval of the
       20 000-point grid (if the grid misses it, of a 300 001-point zoom just under the previous panel's interval — the
       intervals drift down in e as m grows); record the interval, the largest width w_max and m^2 w_max (a scale reading only).
  (W2) at each (word, m <= 2H+8)'s widest grid point, the propagation census has a cell with BOTH ends within 1e-9 of the
       formula's region (an independent instrument, not a width match).
CONTROL (must fire): words of thm:pthresh(3) (U S V, #T(U) even, V not in R*: RST, RSS, RRST, TTST) are empty on the whole grid.
PRIOR ART: [PARTNER-SLIV] (general_triangles.md §s1141 (1): alive iff unclipped non-empty and x_j > m + 1 + e + H; existence
  at every m not derived, audit census 249/312 alive), §s1140 (3)(b) (the V-empty window, 454/454); s1155 routed SLIV to
  the panel-map paper.
DATA: data_index.py --grep sliver -> data/s479_sliver_audit.json (other object: the s479 orphan sliver); --grep partner -> other
  objects (s333b Kac classes). The s1140 audit's t10_sliv.json is scratch, not indexed.
OUTCOME (s1170, 83 s): ALL ITEMS MET — (W1) 16/16 (word, panel) alive on one interval (TTS m = 30 only on the zoom: e-interval
  ~1e-5, below the coarse grid); RS: m = 5 e in (0.78721, 0.79679), w_max 0.0242; m = 30 e in (0.75104, 0.75111), w_max 0.0004;
  m^2 w_max falls slowly (RS 0.60 -> 0.36, TTS 0.19 -> 0.14), so 'O(m^-2)' is a reading, not a law · (W2) 12/12 census ends
  <= 6e-14. Control fires: 12/12 pthresh(3) (word, panel) empty.
Usage: probes/s1170_sliver_witness.py -> data/s1170_sliver_witness.json
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import io, contextlib, json
import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    from s1140_partner_thresh import pcell
    from s1129_tree_threshold import tokword, h_top
    from s1134_panel_coverage import census

OUT = 'data/s1170_sliver_witness.json'
E = 0.5 + (np.arange(20000) + 0.5) / 40000


def scan(W, m, grid=E):
    w = np.array([max(0.0, (lambda c: c[1] - c[0])(pcell(W, e, m))) for e in grid])
    i = np.nonzero(w > 1e-13)[0]
    if not len(i): return None
    k = int(i[np.argmax(w[i])])
    return dict(e_lo=float(grid[i[0]]), e_hi=float(grid[i[-1]]), contiguous=bool(i[-1] - i[0] + 1 == len(i)),
                w_max=float(w[k]), m2w=float(m * m * w[k]), e_best=float(grid[k]), grid=len(grid))


def main():
    rows, ok = [], True
    for W in ('RS', 'RSR', 'RRS', 'TTS'):
        H = h_top(tokword(W))
        prev = None
        for m in sorted({2 * H + 3, 2 * H + 4, 2 * H + 8, 30}):
            r = scan(W, m)
            if r is None and prev is not None:   # below the coarse grid: zoom just under the previous panel's interval
                r = scan(W, m, np.linspace(prev['e_lo'] - 0.01, prev['e_hi'], 300001))
            row = dict(word=W, H=H, m=m, scan=r); prev = r or prev
            if r is None or not r['contiguous']: ok = False
            if r is not None and m <= 2 * H + 8:
                lo, hi = pcell(W, r['e_best'], m)
                cells = census(r['e_best'] / 2, m)['rows']
                d = min(max(abs(c['lo'] - lo), abs(c['hi'] - hi)) for c in cells)
                row['census_end_err'] = float(d); ok &= d < 1e-9
            rows.append(row)
    ctrl = {}
    for W in ('RST', 'RSS', 'RRST', 'TTST'):
        H = h_top(tokword(W))
        ctrl[W] = {m: scan(W, m) is None for m in (2 * H + 3, 2 * H + 4, 30)}
    fired = all(all(v.values()) for v in ctrl.values())
    json.dump(dict(rows=rows, control_empty=ctrl, all_items_met=bool(ok), control_fires=fired), open(OUT, 'w'), indent=1)
    for r in rows:
        s = r['scan']
        print(r['word'], 'm=%d' % r['m'], 'DEAD' if s is None else
              'e in (%.5f, %.5f) w_max %.6f m^2w %.3f%s' % (s['e_lo'], s['e_hi'], s['w_max'], s['m2w'],
              '' if 'census_end_err' not in r else ' census end err %.1e' % r['census_end_err']))
    print('ITEMS MET' if ok else 'ITEMS FAILED', '| control (pthresh(3) empty) fires:', fired)


if __name__ == '__main__':
    main()
