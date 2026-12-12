"""[Deposit] Figure 6 of III (fig5.pdf): the leg of T_G over (G, s) coloured by the closing hit, towards G* = 1 - sqrt(2)/2 and into rho = 3,
drawn from the stored floating-point zooms data/s993_zoom_{c4,c3}.npz (shipped; no recomputation, as in the research run), with
its asserts (boxes, the dashed line, a spot check of 20 pixels per panel against the exact closing hit). Paper III: "The limit map
of perpendicular beams in right triangles III: one continued-fraction rule for the staying finite points on the bottom strip of
every scale". Research name: probes/s1091_figsB_zoom.py, copied verbatim except imports (deposit names), paths (data/ and figs/
under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_all.py.

s1091 (queue s1090-d, referee A on (B) R20) — fig:zoom (tex/tg1b/fig5.pdf) redrawn for legibility. A FIGURE, no claim.

Same data, same panels as probes/s993_tg_picture.paper_fig (s994): the stored floating-point zooms data/s993_zoom_{c4,c3}.npz
(closing hit ell of T_G's unfolded orbit per pixel, columns at generic G = g0 + (j + golden)/NG (g1 - g0), cap 2e5 hits; NO
recomputation). Changes, all presentational:
  * the pixels not closed within the cap (ell = 0) were drawn as single orange pixels (invisible at print size); they are now
    overlaid as enlarged dots (a fixed marker size in points, dark orange with no edge), so they read at print size;
  * panel (b), level 1: the dashed line s = (1 - theta'')zeta/2 of Prop. prop:renorm (T), rho = 3, is drawn black over a white
    underlay (was white on light blue);
  * zoomed axes are drawn directly in the offset coordinate (G - G_m) 10^k, so the tick values are round numbers (were -1.6,
    +0.4, +2.4), and all text is 7.5 pt (was 7).
ASSERTS (each fires if the figure were wrong):
  - each stored box equals s993_tg_picture.chain_box(digits, k) (the box of level k along theta = [0; 1, 4, 1, 4, ...], resp.
    [0; 1, 3, ...]), to 1e-12;
  - the dashed line: on the c3 level-1 box theta = 4(1/2 - G) = [0; 1, 3 + theta''] has 0 <= theta'' < 1 (so c_1 = 1, c_2 = 3,
    rho = 3) and zeta = 1 - theta; the line lies inside the box;
  - spot check of the stored data against the EXACT closing hit (s993_tg_picture.ell_exact, Fractions, at the pixel's float
    (G, s) converted exactly): 20 random closed pixels per panel with ell <= 4000; agreement required on >= 95% (float pixels
    can sit within rounding of a cut point); the count is printed.
Output probes/figs/s1091_B_zoom.{pdf,png}. Not copied into tex/.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import random
from fractions import Fraction as Fr

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
import matplotlib.patheffects as pe

from tg_picture import chain_box, ell_exact, GOLD
from tg_picture import RAMP

plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42, 'mathtext.fontset': 'stix', 'font.family': 'STIXGeneral',
                     'font.size': 7.5})
OPEN = '#c2410c'
CHAINS = {'c4': [(1, 4)] * 4, 'c3': [(1, 3)] * 2}


def spot_check(r, k, rng, n=20, maxell=4000):
    L = r['L'][k]; g0, g1, s0, s1 = r['boxes'][k]
    NS, NG = L.shape
    idx = [(i, j) for i, j in zip(*np.nonzero((L > 0) & (L <= maxell)))]
    ok = 0
    sample = rng.sample(idx, min(n, len(idx)))
    for i, j in sample:
        G = g0 + (j + GOLD) / NG * (g1 - g0)
        S = s0 + (i + 0.5) / NS * (s1 - s0)
        ok += ell_exact(2 * Fr(float(G)), Fr(float(S)), maxell + 10) == int(L[i, j])
    return ok, len(sample)


def main():
    cmap = LinearSegmentedColormap.from_list('seq', RAMP)
    c4, c3 = np.load('data/s993_zoom_c4.npz'), np.load('data/s993_zoom_c3.npz')
    for nm, r in (('c4', c4), ('c3', c3)):
        for k in range(len(r['L'])):
            want = chain_box(CHAINS[nm], k) if k else (0.25, 0.5, 0.0, 1.0)
            assert np.allclose(r['boxes'][k], want, atol=1e-12, rtol=0), (nm, k, r['boxes'][k], want)
    rng = random.Random(1091)
    fig = plt.figure(figsize=(7.2, 4.5))
    gs = fig.add_gridspec(2, 4, hspace=0.55, wspace=0.42)
    panels = [(gs[0, k], c4, k, 'c4') for k in range(4)] + [(gs[1, 0:2], c3, 1, 'c3'), (gs[1, 2:4], c3, 2, 'c3')]
    checks = []
    for n, (slot, r, k, nm) in enumerate(panels):
        ax = fig.add_subplot(slot)
        L = r['L'][k]; g0, g1, s0, s1 = r['boxes'][k]
        NS, NG = L.shape
        zoomed = (nm, k) in (('c4', 2), ('c4', 3), ('c3', 2))
        if zoomed:
            gm = (g0 + g1) / 2; ex = int(np.floor(np.log10(g1 - g0)))
            X = lambda G, gm=gm, ex=ex: (np.asarray(G) - gm) / 10 ** ex
        else:
            X = lambda G: np.asarray(G)
        x0, x1 = float(X(g0)), float(X(g1))
        lg = np.where(L > 0, np.log10(np.maximum(L, 1)), np.nan)
        lo, hi = np.nanpercentile(lg, 1), np.nanpercentile(lg, 99.5)
        ax.imshow(lg, origin='lower', aspect='auto', cmap=cmap, norm=Normalize(lo, max(hi, lo + 1)),
                  interpolation='nearest', extent=(x0, x1, s0, s1), rasterized=True)
        ii, jj = np.nonzero(L == 0)
        Gp = g0 + (jj + GOLD) / NG * (g1 - g0); Sp = s0 + (ii + 0.5) / NS * (s1 - s0)
        ax.scatter(X(Gp), Sp, s=0.35, c=OPEN, lw=0, rasterized=True, zorder=3)
        nxt = [r['boxes'][k + 1]] if k + 1 < len(r['L']) else []
        if nm == 'c4' and k == 0:
            nxt.append(c3['boxes'][1])
        for j, b in enumerate(nxt):
            ax.add_patch(Rectangle((float(X(b[0])), b[2]), float(X(b[1]) - X(b[0])), b[3] - b[2], fill=False,
                                   ec='#b91c1c', lw=1.0, ls='-' if j == 0 else (0, (3, 1.5)), zorder=4))
        if nm == 'c3' and k == 1:
            G = np.linspace(g0, g1, 400); th = 4 * (0.5 - G)
            t2 = 1 / (1 / th - 1) - 3
            assert np.all((t2 >= -1e-12) & (t2 <= 1 + 1e-12)), 'not the c_1 = 1, c_2 = 3 cylinder'
            zeta = 1 - th
            yy = (1 - t2) * zeta / 2
            assert np.all((yy >= s0) & (yy <= s1))
            ax.plot(X(G), yy, color='black', lw=1.0, ls=(0, (4, 2)), zorder=5,
                    path_effects=[pe.Stroke(linewidth=2.2, foreground='white'), pe.Normal()])
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        ax.set_xlim(x0, x1)
        ax.xaxis.set_major_locator(MaxNLocator(3)); ax.yaxis.set_major_locator(MaxNLocator(4))
        if zoomed:
            ax.set_xlabel(r'$(G - %.7f)\cdot 10^{%d}$' % (gm, -ex))
        else:
            ax.set_xlabel(r'$G$')
        if n in (0, 4):
            ax.set_ylabel(r'$s$')
        lab = (r'(a) $\vartheta = [0; 1, 4, 1, 4, \dots]$, level %d' if nm == 'c4' else
               r'(b) $\vartheta = [0; 1, 3, \dots]$, level %d') % k
        ax.set_title(lab if n in (0, 4) else 'level %d' % k, loc='left', fontsize=7.5)
        ok, tot = spot_check(r, k, rng)
        checks.append((nm, k, ok, tot, int((L == 0).sum()), L.size))
    for nm, k, ok, tot, nopen, size in checks:
        print(f'{nm} level {k}: exact spot check {ok}/{tot}; not closed within the cap {nopen} of {size} pixels '
              f'({100 * nopen / size:.3f}%)')
    assert sum(c[2] for c in checks) >= 0.95 * sum(c[3] for c in checks), checks
    for ext in ('pdf', 'png'):
        fig.savefig('figs/fig5.' + ext, dpi=200, bbox_inches='tight')
    print('wrote figs/fig5.{pdf,png}\nALL_OK')


if __name__ == '__main__':
    main()
