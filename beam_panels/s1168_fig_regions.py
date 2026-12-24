"""[Deposit] TGT, Figure 5 (fig:regions) and its checks quoted in Section 11. Run by run_tgt.py. Paper: TGT = "Perpendicular beams in
right triangles: above G = 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from
a threshold panel on" (in preparation).
Research name: probes/s1168_fig_regions.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any), the output paths (figs/ under beam_panels/; no copy into the paper's source tree) and this paragraph.

s1168 — tgt referee A R15 (c): figure for Theorem B (B1)/(B4) and Remark rem:offwindow — panel-m regions in the (e, s) plane.

Left: RT (H = 2, threshold 6) at m = 6, 10, 40 and the limit cell (the Theorem 5.2 closed form at m = 10^5, as in Table 2):
the regions close in on the limit cell from below. Right: RSRS (H = 2, threshold 6) at m = 6, 10, 15, 40 and the limit cell:
up to m = 15 the region lies wholly off the limit cell's e-window (rem:offwindow, re-measured s1168 with bisected edges).
Regions: s in (B_0 - hi_W(e), B_0 - lo_W(e)), B_0 = U_{e+1}, from s1132_tree_cell.cell (Theorem thm:cell), on 400 e-points per
window between bisected window ends (s1156_tgt_examples.edges).
CONTROLS (asserted): (i) each window is one interval (B5) on a 20000-point grid; (ii) at the midpoint e of each finite-m window
  the billiard (s1134_panel_coverage.census, propagation, no closed form) has a cell with word W whose ends equal the closed form
  to 1e-8; (iii) RSRS's window is disjoint from the limit window at m = 15 and meets it at m = 16, RT's meets it at every m drawn.
Not pre-registered: a figure.  PRIOR ART: tgt has no figure (R15); Table 2 (s1156_tgt_examples) lists the same windows as
  numbers; [NCYL-793] (s1149 mesh) is the source of the off-window statement, amended s1168 (its 1/4000 grid gave 16, 17).
  DATA: none (closed forms, seconds; census ~1 min).
Output: tex/tgt/fig_regions.pdf (TrueType fonts); data/scratch/s1168/fig_regions.png.
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1168_fig_regions.py
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import math
import os

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt

from s1132_tree_cell import cell
from s1134_panel_coverage import census
from s1156_tgt_examples import edges, tree_width

MINF = 100000
PANELS = [('RT', (6, 10, 40)), ('RSRS', (6, 10, 15, 40))]
COL = {6: '#c44e52', 10: '#dd8452', 15: '#55a868', 40: '#4c72b0'}


def window(W, m):
    ed, a0, a1 = edges(tree_width(W, m), 1, 2, N=20000)
    assert not a0 and not a1 and len(ed) == 2 and ed[0][1] == 'up' and ed[1][1] == 'down', (W, m, ed)
    return ed[0][0], ed[1][0]


def region(W, m, n=400):
    a, b = window(W, m); es, lo, hi = [], [], []
    for k in range(n + 1):
        e = a + (b - a) * k / n
        e = min(max(e, a + 1e-12), b - 1e-12)
        al = math.pi / (2 * m + e); B0 = math.sin((e + 1) * al) / math.sin(al)
        l, h, *_ = cell(W, e, m)
        if h - l <= 0: continue
        es.append(e); lo.append(B0 - h); hi.append(B0 - l)
    return (a, b), es, lo, hi


def control(W, m):
    a, b = window(W, m); e = (a + b) / 2
    al = math.pi / (2 * m + e); B0 = math.sin((e + 1) * al) / math.sin(al); l, h, *_ = cell(W, e, m)
    rows = [r for r in census(e / 2, m)['rows'] if r['fam'] == 'T:tree' and r['addr'] == W]
    assert len(rows) == 1 and abs(rows[0]['lo'] - (B0 - h)) < 1e-8 and abs(rows[0]['hi'] - (B0 - l)) < 1e-8, (W, m, rows)


def main():
    fig, axs = plt.subplots(1, 2, figsize=(5.4, 2.7), gridspec_kw=dict(wspace=0.38))
    for ax, (W, ms) in zip(axs, PANELS):
        (la, lb), es, lo, hi = region(W, MINF)
        for m in ms:
            control(W, m)
            (a, b), xs, l, h = region(W, m)
            ov = min(b, lb) - max(a, la)
            print(f"{W:5} m={m:3} window ({a:.6f}, {b:.6f})  limit ({la:.6f}, {lb:.6f})  overlap {ov:+.2e}")
            if W == 'RT': assert ov > 0
            if W == 'RSRS' and m == 15: assert ov < 0
            ax.fill_between(xs, l, h, color=COL[m], alpha=0.55, lw=0, label=f'$m = {m}$')
        if W == 'RSRS':
            a16, b16 = window(W, 16); assert min(b16, lb) - max(a16, la) > 0
        ax.fill(es + es[::-1], lo + hi[::-1], facecolor='none', edgecolor='black', lw=0.9, label='limit cell')
        ax.set_title(f'${W}$', fontsize=9)
        ax.set_xlabel('$e$', fontsize=9, labelpad=1); ax.set_ylabel('$s$', fontsize=9, labelpad=1)
        ax.tick_params(labelsize=7)
        ax.ticklabel_format(useOffset=False)
    for ax in axs: ax.legend(fontsize=7, loc='upper left', frameon=False, handlelength=1.2, borderaxespad=0.2)  # s1168 referee B B34
    fig.savefig('figs/fig_regions.pdf', bbox_inches='tight')
    fig.savefig('figs/fig_regions.png', dpi=150, bbox_inches='tight')
    print('wrote figs/fig_regions.pdf')


if __name__ == '__main__':
    main()
