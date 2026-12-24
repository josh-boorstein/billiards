"""[Deposit] TGT, Figure 2 (fig:stair). Run by run_tgt.py. Paper: TGT = "Perpendicular beams in right triangles: above G = 1/4, every
staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on" (in
preparation).
Research name: probes/s1168_fig_stair.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any), the output paths (figs/ under beam_panels/; no copy into the paper's source tree) and this paragraph.

s1168 — tgt referee A R15 (a): figure for Proposition prop:stair / prop:cap — the capped staircase of pair 0 at a panel.

Panel m = 8, e = 1.4 (pair 0 = (0, e - 2), case II, b* = e, k_0 = 0; Corollary cor:panel (i)): levels Lambda_h = [0, L_h),
h = 0..H_c = 3, gaps g_h = U_{2h+1} - U_{e+2h-1}, f_h = U_{e+2h+1} - U_{2h+1} (Definition def:pair). Each level is drawn twice:
the upper strip is its partition into the pieces D = [0, g_h), U = [g_h, g_h + g_{h+1}), Z = [g_h + g_{h+1}, L_h); the lower strip
its partition into landing zones, Z-landings [0, f_h - g_{h+1}), D-landings from h + 1 (next g_{h+1}), U-landings from h - 1 (top
g_h). Arrows: each piece to its landing zone. At h = 0 the U-landings are the launches from the leg (y = B_0 - s) and a level-0 D
returns to the leg (s1168, referee B B33: Λ_0's top landing zone is labelled 'launch zone', not U). m - k = 8 even, so the cap H_c = 3 has g_{H_c + 1} = 0: no U piece.
CONTROLS (asserted): the three pieces and the three landing zones each tile [0, L_h) with non-negative lengths; g_{H_c+1} = 0 and
  f_{H_c} > 0 (the even cap of prop:cap (3)); each piece has the length of its landing zone (D_h -> h - 1, U_h -> h + 1, Z_h -> h);
  for one interior point per piece, Proposition prop:stair's landing formula lands it inside the drawn landing zone.
Not pre-registered: a figure.  PRIOR ART: tgt has no figure (R15).  DATA: none (closed forms).
Output: tex/tgt/fig_stair.pdf (TrueType fonts); data/scratch/s1168/fig_stair.png.
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1168_fig_stair.py
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import math
import os

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

M, E = 8, 1.4
AL = math.pi / (2 * M + E)
U = lambda x: math.sin(x * AL) / math.sin(AL)
HC = (M - 1) // 2
g = lambda h: U(2 * h + 1) - U(E + 2 * h - 1)
f = lambda h: U(E + 2 * h + 1) - U(2 * h + 1)
L = lambda h: g(h) + f(h)
COL = {'D': '#c44e52', 'U': '#55a868', 'Z': '#4c72b0'}
TOP, BOT = (0.06, 0.30), (-0.30, -0.06)          # strip offsets within a level


def pieces(h):
    gh, g1 = g(h), (g(h + 1) if h < HC else 0.0)
    return {'D': (0, gh), 'U': (gh, gh + g1), 'Z': (gh + g1, L(h))}


def landings(h):
    g1 = g(h + 1) if h < HC else 0.0
    return {'Z': (0, f(h) - g1), 'D': (f(h) - g1, f(h)), 'U': (f(h), L(h))}


def land(h, kind, y):
    """Proposition prop:stair: (target level, landing coordinate)."""
    if kind == 'D': return h - 1, y + f(h - 1) - g(h)
    if kind == 'U': return h + 1, y - g(h) + f(h + 1)
    return h, y - g(h) - g(h + 1)


def check():
    assert abs(g(HC + 1)) < 1e-12 and f(HC) > 1e-3, 'not the even cap'
    for h in range(HC + 1):
        for part in (pieces(h), landings(h)):
            iv = sorted(part.values()); assert all(b - a >= -1e-12 for a, b in iv)
            assert abs(iv[0][0]) < 1e-12 and abs(iv[-1][1] - L(h)) < 1e-12
            assert all(abs(iv[i][1] - iv[i + 1][0]) < 1e-12 for i in range(len(iv) - 1))
        for kind, (a, b) in pieces(h).items():
            if b - a < 1e-12 or (kind == 'D' and h == 0): continue
            t, y = land(h, kind, (a + b) / 2); la, lb = landings(t)[kind]
            assert abs((b - a) - (lb - la)) < 1e-12 and la < y < lb, (h, kind)


def strip(ax, h, part, off, labels=True, fs=7):
    for kind, (a, b) in part.items():
        if b - a < 1e-12: continue
        ax.add_patch(Rectangle((a, h + off[0]), b - a, off[1] - off[0], facecolor=COL[kind], alpha=0.85 if off == TOP else 0.35,
                               edgecolor='black', lw=0.5))
        if labels and b - a > 0.06:
            txt = 'launch zone' if (h == 0 and off == BOT and kind == 'U') else f'$\\mathtt{{{kind}}}$'
            ax.text((a + b) / 2, h + (off[0] + off[1]) / 2, txt, ha='center', va='center', fontsize=fs,
                    color='white' if off == TOP else 'black')


def arrow(ax, x0, y0, x1, y1, kind, rad=0.0):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=6, lw=0.6, color=COL[kind],
                                 connectionstyle=f'arc3,rad={rad}', shrinkA=1, shrinkB=1))


def main():
    check()
    fig, ax = plt.subplots(figsize=(5.4, 3.4))
    for h in range(HC + 1):
        strip(ax, h, pieces(h), TOP); strip(ax, h, landings(h), BOT)
        ax.text(-0.05, h, f'$\\Lambda_{h}$', ha='right', va='center', fontsize=8)
        for kind, (a, b) in pieces(h).items():
            if b - a < 1e-12: continue
            x0 = (a + b) / 2
            if kind == 'D' and h == 0:
                arrow(ax, x0, TOP[0], x0, -0.75, 'D'); continue
            t = {'D': h - 1, 'U': h + 1, 'Z': h}[kind]; la, lb = landings(t)[kind]; x1 = (la + lb) / 2
            if kind == 'D': arrow(ax, x0, h + TOP[0], x1, t + BOT[1], 'D', rad=-0.15)
            elif kind == 'U': arrow(ax, x0, h + TOP[1], x1, t + BOT[0], 'U', rad=-0.15)
            else: arrow(ax, x0, h + TOP[0], x1, h + BOT[1], 'Z', rad=0.0)
    la, lb = landings(0)['U']
    arrow(ax, (la + lb) / 2, -0.75, (la + lb) / 2, BOT[0], 'U')
    ax.text((la + lb) / 2, -0.8, 'launches from the leg', ha='center', va='top', fontsize=7)
    ax.text(g(0) / 2, -0.8, 'return to the leg', ha='center', va='top', fontsize=7)
    ax.text(L(HC) + 0.05, HC + 0.18, f'cap $H_c = {HC}$: $g_{{{HC + 1}}} = 0$, no $\\mathtt{{U}}$', ha='left', va='center', fontsize=7)
    ax.text(L(0) + 0.04, TOP[0] + 0.12, 'pieces', ha='left', va='center', fontsize=7)
    ax.text(L(0) + 0.04, (BOT[0] + BOT[1]) / 2, 'landings', ha='left', va='center', fontsize=7)
    ax.set_xlim(-0.25, 2.35); ax.set_ylim(-1.05, HC + 0.55)
    ax.set_yticks([]); ax.set_xlabel('$y$', fontsize=9, labelpad=1); ax.tick_params(labelsize=7)
    for s in ('left', 'right', 'top'): ax.spines[s].set_visible(False)
    fig.savefig('figs/fig_stair.pdf', bbox_inches='tight')
    fig.savefig('figs/fig_stair.png', dpi=150, bbox_inches='tight')
    print('levels', [(h, round(g(h), 4), round(f(h), 4)) for h in range(HC + 2)])
    print('wrote figs/fig_stair.pdf')


if __name__ == '__main__':
    main()
