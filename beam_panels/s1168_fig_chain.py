"""[Deposit] TGT, Figure 6 (fig:chain). Run by run_tgt.py. Paper: TGT = "Perpendicular beams in right triangles: above G = 1/4, every
staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on" (in
preparation).
Research name: probes/s1168_fig_chain.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any), the output paths (figs/ under beam_panels/; no copy into the paper's source tree) and this paragraph.

s1168 — tgt referee A R15 (g) ⊕ R11: figure for Theorem thm:lift (B3), the chain of cores on the leg.

Class point xi = [1; 5, 2, 4], G* = 1/(2 xi) = 49/116, address w = RRTTR (|w| = 5), C(w) = {∅, R, RRT, RRTT}, W_low = RRTT;
panel m = 2|w| + 1 = 11 (the threshold of Theorem thm:lift), gluing root e_m from s1141_lift_margins.gluing.
Consecutive words of C(w) differ by v = R, RT (= RTR^0), T: three of the four link types of Step 3.
Top: the leg at (m, e_m) — the exit cell u = (c_e - 1, 1) and the four partner cells, linked end to end from s = c_e - 1 down to
s = 0. Bottom: zoom on s in [0, ZOOM] at e_m - D1, e_m, e_m + D2: off the root the chain still links but its lower end misses 0;
above the root it stops short (a gap of other words below it), below the root the core of W_low has passed s = 0 and its cell is
empty (the gap now sits under C(RRT)).
Every interval drawn is a billiard cell: exact interval propagation of the unfolding (s1134_panel_coverage.census, words read
at midpoints, no closed form).
CONTROLS (asserted): at e_m the partition is exactly u and the four C(w) cells in the order of thm:lift (1), tiling the leg;
  at each e the C(w) cells present share ends with their neighbours in the chain (1e-9), and the cells outside the chain, with the
  census's dropped measure (cells below its width floor), fill exactly [0, lower end of the chain).
Not pre-registered: a figure.  PRIOR ART: tgt has no figure (R15); s1115_fig_tiling draws the T_G-limit telescoping for the
  glue note, not billiard cells at finite m.  DATA: none (census recomputed, ~1 min).
Output: tex/tgt/fig_chain.pdf (TrueType fonts); data/scratch/s1168/fig_chain.png.
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1168_fig_chain.py
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import os
from fractions import Fraction

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from s1134_panel_coverage import census
from s1141_lift_margins import gluing, predicted

G = Fraction(49, 116); W = 'RRTTR'; M = 11; D1, D2 = 0.0005, 0.001; ZOOM = 0.08
CHAIN = ['', 'R', 'RRT', 'RRTT']                       # shallow -> deep = top -> bottom on the leg
LINKS = {('', 'R'): 'R', ('R', 'RRT'): 'RT', ('RRT', 'RRTT'): 'T'}
COL = {'u': '#d9d9d9', '': '#4c72b0', 'R': '#55a868', 'RRT': '#c44e52', 'RRTT': '#8172b2'}
LAB = {'u': '$u$', '': r'$C(\varnothing)$', 'R': '$C(R)$', 'RRT': '$C(RRT)$', 'RRTT': '$C(RRTT)$'}


def split(rows):
    chain = {r['addr']: (r['lo'], r['hi']) for r in rows if r['fam'] == 'P:tree' and r['addr'] in CHAIN}
    u = [(r['lo'], r['hi']) for r in rows if r['fam'] == 'P:u']
    other = [(r['lo'], r['hi']) for r in rows if not (r['fam'] == 'P:tree' and r['addr'] in CHAIN) and r['fam'] != 'P:u']
    return chain, u, other


def check(chain, u, other, root, dropped):
    present = [p for p in CHAIN if p in chain]
    assert len(u) == 1 and abs(chain[''][1] - u[0][0]) < 1e-9, 'chain does not start at the bottom of u'
    for a, b in zip(present, present[1:]):
        assert CHAIN.index(b) == CHAIN.index(a) + 1, (a, b)
        assert abs(chain[a][0] - chain[b][1]) < 1e-9, ('link', a, b)
    low = chain[present[-1]][0]
    if root:
        assert present == CHAIN and abs(low) < 1e-12 and not other, 'root partition is not u + C(w)'
    else:
        assert other and abs(min(o[0] for o in other)) < 1e-12 and abs(max(o[1] for o in other) - low) < 1e-9
        assert abs(sum(o[1] - o[0] for o in other) + dropped - low) < 1e-9, ('others do not fill [0, low)', sum(o[1] - o[0] for o in other), dropped, low)
    return present, low


def bar(ax, lo, hi, y, key, h=0.5, hatch=None):
    ax.add_patch(Rectangle((lo, y - h / 2), hi - lo, h, facecolor=COL.get(key, 'white'), edgecolor='black', lw=0.6, hatch=hatch))


def main():
    assert predicted(W) == sorted(CHAIN)
    m0, ge = gluing(G); assert m0 == M
    em = ge(M); runs = {}
    for tag, e in (('below', em - D1), ('root', em), ('above', em + D2)):
        c = census(e / 2, M); assert c['tiling']
        chain, u, other = split(c['rows']); present, low = check(chain, u, other, tag == 'root', c['dropped'])
        runs[tag] = dict(e=e, chain=chain, u=u[0], other=other, present=present, low=low)
        print(f"{tag:5} e={e:.6f}  chain {present}  lower end {low:.5f}  other cells {len(other)}  dropped measure {c['dropped']:.1e}")

    fig = plt.figure(figsize=(5.4, 3.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.55], hspace=0.62)
    # top: the whole leg at the root
    ax = fig.add_subplot(gs[0]); r = runs['root']
    bar(ax, *r['u'], 0, 'u')
    ax.text(sum(r['u']) / 2, 0, LAB['u'], ha='center', va='center', fontsize=9)
    for p in CHAIN:
        lo, hi = r['chain'][p]; bar(ax, lo, hi, 0, p)
        if hi - lo > 0.15: ax.text((lo + hi) / 2, 0, LAB[p], ha='center', va='center', fontsize=9, color='white')
    for p, x in (('RRT', 0.15), ('RRTT', 0.0)):
        lo, hi = r['chain'][p]
        ax.annotate(LAB[p], xy=((lo + hi) / 2, -0.25), xytext=(x, -0.95), fontsize=8, ha='left', va='center',
                    arrowprops=dict(arrowstyle='-', lw=0.5))
    # the links: a shared end of consecutive cores, labelled by v = p^{-1} p'
    for ((a, b), v), xt in zip(LINKS.items(), (0.3737, 0.17, 0.07)):
        x = r['chain'][a][0]
        ax.plot([x], [0.25], marker='o', ms=3.2, color='black', zorder=5)
        ax.annotate(f'$v = {v}$', xy=(x, 0.27), xytext=(xt, 0.95), fontsize=8, ha='center', va='center',
                    arrowprops=dict(arrowstyle='-', lw=0.5))
    ax.plot([r['u'][0]], [0.25], marker='o', ms=3.2, color='black', zorder=5)
    ax.annotate('chain starts: $s = c_e - 1$', xy=(r['u'][0], 0.27), xytext=(r['u'][0], 0.95), fontsize=8, ha='center',
                va='center', arrowprops=dict(arrowstyle='-', lw=0.5))
    ax.set_xlim(-0.01, 1.01); ax.set_ylim(-1.2, 1.3); ax.set_yticks([])
    for s in ('left', 'right', 'top'): ax.spines[s].set_visible(False)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1]); ax.tick_params(labelsize=8)
    ax.set_title(f'the leg at $m = {M}$, $e = e_m = {em:.5f}$', fontsize=9)
    # bottom: zoom at three e
    ax = fig.add_subplot(gs[1])
    for y, tag, name in ((2, 'below', rf'$e_m - {D1:g}$'), (1, 'root', '$e_m$'), (0, 'above', rf'$e_m + {D2:g}$')):
        r = runs[tag]
        for o in r['other']: bar(ax, max(o[0], 0), min(o[1], ZOOM), y, 'other', hatch='////')
        for p in r['present']:
            lo, hi = r['chain'][p]
            if lo < ZOOM: bar(ax, lo, min(hi, ZOOM), y, p)
            if hi - lo > 0.012 and lo < ZOOM:
                ax.text((lo + min(hi, ZOOM)) / 2, y, LAB[p][:-1] + '$' if False else LAB[p], ha='center', va='center',
                        fontsize=7, color='white')
        ax.text(-0.002, y, name, ha='right', va='center', fontsize=8)
        if tag != 'root':
            ax.annotate('', xy=(0, y + 0.36), xytext=(r['low'], y + 0.36), arrowprops=dict(arrowstyle='<->', lw=0.6))
        if tag == 'below':
            ax.text(r['low'] / 2, y + 0.47, r'$C(RRTT) = \varnothing$', ha='center', va='bottom', fontsize=7)
    ax.set_xlim(0, ZOOM); ax.set_ylim(-0.5, 2.75); ax.set_yticks([])
    for s in ('left', 'right', 'top'): ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8); ax.set_xlabel('$s$', fontsize=9, labelpad=1)
    ax.set_title(rf'the bottom of the leg, $s \in [0, {ZOOM:g}]$, at three values of $e$', fontsize=9)
    fig.savefig('figs/fig_chain.pdf', bbox_inches='tight')
    fig.savefig('figs/fig_chain.png', dpi=150, bbox_inches='tight')
    print('wrote figs/fig_chain.pdf')


if __name__ == '__main__':
    main()
