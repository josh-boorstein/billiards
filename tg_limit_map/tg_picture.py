"""[Deposit] Library: chain_box and ell_exact for fig_zoom.py (Figure 6 of III), and the generator of its stored floating-point zooms
data/s993_zoom_{c4,c3}.npz (zoom_run; research names kept; not run by run_all.py). Paper III: "The limit map of perpendicular
beams in right triangles III: one continued-fraction rule for the staying finite points on the bottom strip of every scale".
Research name: probes/s993_tg_picture.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under
tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through run_all.py. The palette it imported from
probes/s661_butterfly.py (a module with a large import closure of its own) is inlined.

s993 — the a₁ → ∞ limit T_G drawn like data/s661_gauss_repeat.png (user: *graph T_G like we did for the Gauss panels*).
A FIGURE, no claim.

OBJECT: the limit calculus of general_triangles.md §s980 / §s983 (= T_G, Theorem K; probes/s983_tg_class.walk), run to CLOSURE
(not stopped at the first climb): state (k₁, k₂, p), launch (0, 0, s), step
  sg = sgn p;  k₁′ = −k₁ + sg;  F = −p + k₁′e − k₂;  d = round(F/(2sg));  k₂′ = −k₂ − 2sg·d;  p′ = −p + 2(k₁′e + k₂′);
close when k₁′ = k₂′ = 0; ℓ = the hit count at closure (the fan count, as in s661). e = 2G.
Float, vectorised over every pixel at once (numpy); columns at G = (j + φ)/NG with φ = golden fraction (generic, irrational-like G).
Pixels that do not close by the cap are drawn in a separate colour (OPEN): at a generic G these are slow, not open — the cap is
reported on the figure.
Modes:
  check N   — N random (G, s) against the exact walk's closure hit (Fraction arithmetic; s983_tg_class.walk stops at climbs, so
              the exact reference here is a Fraction copy of the same step run to closure).
  run NG NS CAP  → data/s993_tg_picture.npz ;  plot → data/s993_tg_picture.png (+ zoom panels).
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import sys, math, time
import numpy as np
from fractions import Fraction as Fr
SURF, INK, INK2 = '#fcfcfb', '#0b0b0b', '#52514e'             # deposit: probes/s661_butterfly.py's palette, inlined
RAMP = ['#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#256abf', '#184f95', '#0d366b']

GOLD = (math.sqrt(5) - 1) / 2


def ell_exact(e, s, cap):
    k1, k2, p = 0, 0, s
    for n in range(1, cap + 1):
        sg = 1 if p > 0 else -1
        k1n = -k1 + sg; F = -p + k1n * e - k2
        d = math.floor(F / (2 * sg) + Fr(1, 2)); k2n = -k2 - 2 * sg * d
        if k1n == 0 and k2n == 0: return n
        p = -p + 2 * (k1n * e + k2n); k1, k2 = k1n, k2n
    return 0


def ell_float(G, S, cap):
    """G, S: flat arrays (same length). Returns ℓ (int32, 0 = not closed by cap)."""
    e = 2.0 * G.astype(np.float64)
    p = S.astype(np.float64).copy()
    k1 = np.zeros_like(p); k2 = np.zeros_like(p)
    out = np.zeros(p.shape, np.int32)
    idx = np.arange(p.size)
    for n in range(1, cap + 1):
        sg = np.where(p > 0, 1.0, -1.0)
        k1n = -k1 + sg
        F = -p + k1n * e[idx] - k2
        d = np.floor(F / (2 * sg) + 0.5)
        k2n = -k2 - 2 * sg * d
        done = (k1n == 0) & (k2n == 0)
        if done.any():
            out[idx[done]] = n
            keep = ~done
            idx, p, k1, k2, k1n, k2n = idx[keep], p[keep], k1[keep], k2[keep], k1n[keep], k2n[keep]
            if idx.size == 0: break
        p = -p + 2 * (k1n * e[idx] + k2n); k1, k2 = k1n, k2n
    return out


def check(N):
    rng = np.random.default_rng(993); bad = 0; tot = 0
    for _ in range(N):
        q = int(rng.integers(50, 4000)); pnum = int(rng.integers(1, q)); G = Fr(pnum, q)
        s = Fr(int(rng.integers(1, 10**6)), 10**6)
        a = ell_exact(2 * G, s, 3000)
        b = int(ell_float(np.array([float(G)]), np.array([float(s)]), 3000)[0])
        tot += 1; bad += a != b
        if a != b and bad < 6: print('MISMATCH', G, s, a, b)
    print('checked', tot, 'mismatches', bad)


def run(NG, NS, cap):
    G = (np.arange(NG) + GOLD) / NG
    S = (np.arange(NS) + 0.5) / NS
    GG, SS = np.meshgrid(G, S)           # rows = s, cols = G
    t0 = time.time()
    L = ell_float(GG.ravel(), SS.ravel(), cap).reshape(NS, NG)
    np.savez_compressed('data/s993_tg_picture.npz', L=L, G=G, S=S, cap=cap)
    print('ran %dx%d cap %d in %.0fs; open (not closed by cap) %.4f' % (NG, NS, cap, time.time() - t0, (L == 0).mean()))


def plot():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    sys.path.insert(0, 'probes')
    r = np.load('data/s993_tg_picture.npz'); L = r['L']; cap = int(r['cap'])
    img = np.where(L > 0, np.log10(np.maximum(L, 1)), np.nan)
    cmap = LinearSegmentedColormap.from_list('seq', RAMP); cmap.set_bad('#e0884a')   # OPEN = warm
    norm = Normalize(0, 6)
    plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK2,
                         'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK})
    fig, ax = plt.subplots(figsize=(11, 6.2), facecolor=SURF)
    im = ax.imshow(img, origin='lower', aspect='auto', cmap=cmap, norm=norm, interpolation='nearest', extent=(0, 1, 0, 1))
    for n in range(2, 8):
        ax.axvline(1 / n, color=INK2, lw=0.6, ls=(0, (2, 3)))
    ax.set_xticks([0, 0.25, 1 / 3, 0.5, 1]); ax.set_xticklabels(['0', '¼', '⅓', '½', '1'])
    for side in ('top', 'right'): ax.spines[side].set_visible(False)
    ax.set_xlabel('G'); ax.set_ylabel('launch height s on the leg')
    cb = fig.colorbar(im, ax=ax, pad=0.01, fraction=0.03); cb.set_label('fan count ℓ  (log₁₀)', color=INK2); cb.outline.set_visible(False)
    ax.set_title('T_G (the a₁ → ∞ limit of the Gauss strips): leg partition, %d×%d pixels at generic G; orange = not closed within %d hits;'
                 ' dotted: G = 1/n' % (L.shape[1], L.shape[0], cap), loc='left', fontsize=10, color=INK)
    fig.savefig('data/s993_tg_picture.png', dpi=130, facecolor=SURF, bbox_inches='tight')
    print('wrote data/s993_tg_picture.png')


if __name__ == '__main__' and sys.argv[1] in ('check', 'run', 'plot'):
    cmd = sys.argv[1]
    if cmd == 'check': check(int(sys.argv[2]))
    elif cmd == 'run': run(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    elif cmd == 'plot': plot()


# ---- zooms (s993, user: *let's try zooming in on the image*) ----
def inv2(sig2, c2, c1=1):
    """σ with digits c1, c2 followed by σ″ (the two-step Gauss map inverse)."""
    return 1.0 / (c1 + 1.0 / (c2 + sig2))


def chain_box(digs, k):
    """the (G, s) box of level k along the digit chain digs = [(c1, c2), ...]: σ-cylinder ends and the s-height max Πζ."""
    ends = []
    for sig_tail in (0.0, 1.0):
        sg = sig_tail
        for c1, c2 in reversed(digs[:k]): sg = inv2(sg, c2, c1)
        ends.append(sg)
    zmax = 0.0
    for sig_tail in np.linspace(0, 1, 201):
        sg, z = sig_tail, 1.0
        for c1, c2 in reversed(digs[:k]):
            sg = inv2(sg, c2, c1); z *= 1 - c1 * sg
        zmax = max(zmax, z)
    G = sorted(0.5 - e / 4 for e in ends)
    return G[0], G[1], 0.0, zmax if k else 1.0


def zoom_run(name, digs, K, NG, NS, cap):
    boxes, Ls = [], []
    for k in range(K + 1):
        g0, g1, s0, s1 = chain_box(digs, k) if k else (0.25, 0.5, 0.0, 1.0)
        G = g0 + (np.arange(NG) + GOLD) / NG * (g1 - g0)
        S = s0 + (np.arange(NS) + 0.5) / NS * (s1 - s0)
        GG, SS = np.meshgrid(G, S)
        t0 = time.time()
        L = ell_float(GG.ravel(), SS.ravel(), cap).reshape(NS, NG)
        print('%s level %d box G (%.6g, %.6g) s (0, %.4g): %.0fs, unclosed %.4f, median ℓ %d' % (
            name, k, g0, g1, s1, time.time() - t0, (L == 0).mean(), int(np.median(L[L > 0]))))
        boxes.append((g0, g1, s0, s1)); Ls.append(L)
    np.savez_compressed('data/s993_zoom_%s.npz' % name, L=np.array(Ls), boxes=np.array(boxes), cap=cap)


def zoom_plot(name, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.patches import Rectangle
    sys.path.insert(0, 'probes')
    r = np.load('data/s993_zoom_%s.npz' % name); Ls, boxes, cap = r['L'], r['boxes'], int(r['cap'])
    cmap = LinearSegmentedColormap.from_list('seq', RAMP); cmap.set_bad('#e0884a')
    plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK2,
                         'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK})
    K = len(Ls)
    fig, axs = plt.subplots(1, K, figsize=(4.2 * K, 4.4), facecolor=SURF)
    for k, ax in enumerate(np.atleast_1d(axs)):
        L = Ls[k]; g0, g1, s0, s1 = boxes[k]
        lg = np.where(L > 0, np.log10(np.maximum(L, 1)), np.nan)
        lo, hi = np.nanpercentile(lg, 1), np.nanpercentile(lg, 99.5)
        ax.imshow(lg, origin='lower', aspect='auto', cmap=cmap, norm=Normalize(lo, max(hi, lo + 1)),
                  interpolation='nearest', extent=(g0, g1, s0, s1))
        if k + 1 < K:
            b = boxes[k + 1]
            ax.add_patch(Rectangle((b[0], b[2]), b[1] - b[0], b[3] - b[2], fill=False, ec='#c0392b', lw=1.2))
        for side in ('top', 'right'): ax.spines[side].set_visible(False)
        ax.set_title('level %d   ℓ ≈ 10^%.1f–10^%.1f' % (k, lo, hi), loc='left', fontsize=9, color=INK)
        from matplotlib.ticker import MaxNLocator, FuncFormatter
        ax.xaxis.set_major_locator(MaxNLocator(4))
        if k >= 2:
            gm = (g0 + g1) / 2; sc = 10 ** int(np.floor(np.log10(g1 - g0)))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _p, gm=gm, sc=sc: '%+.2f' % ((v - gm) / sc)))
            ax.set_xlabel('(G − %.7f) / %g' % (gm, sc))
        else:
            ax.set_xlabel('G')
        if k == 0: ax.set_ylabel('launch height s')
    fig.suptitle(title + '   (red box = next panel; colour = log₁₀ ℓ rescaled per panel; orange = not closed within %d hits)' % cap,
                 x=0.01, ha='left', fontsize=10, color=INK)
    fig.savefig('data/s993_zoom_%s.png' % name, dpi=130, facecolor=SURF, bbox_inches='tight')
    print('wrote data/s993_zoom_%s.png' % name)


if __name__ == '__main__' and sys.argv[1] in ('zoom', 'zplot'):
    CHAINS = {'c4': ([(1, 4)] * 4, 'T_G zoomed along σ = [0; 1, 4, 1, 4, …] (c₂ ≡ 0 mod 4: the copy (S) at every level)'),
              'c3': ([(1, 3)] * 2, 'T_G zoomed into the c₂ = 3 wedge σ = [0; 1, 3, …] (ρ = 3: no copy)'),
              'c8': ([(1, 8)] * 3, 'T_G zoomed along σ = [0; 1, 8, 1, 8, …]')}
    nm = sys.argv[2]; digs, title = CHAINS[nm]
    if sys.argv[1] == 'zoom': zoom_run(nm, digs, int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]))
    else: zoom_plot(nm, title)


# ---- paper 2 figure (s994, queue s993-b: "c₂ = 4 zoom row ⊕ c₂ = 3 panel beside prop:renorm") ----
def paper_fig():
    """Fig 5 of tex/beam2/beam2.tex from the stored zooms data/s993_zoom_{c4,c3}.npz (no recomputation).
    Row 1: c4 levels 0-3 (the (S) copy at every level, G* = 1 − √2/2); the c3 level-1 box is drawn on panel 0 too.
    Row 2: c3 levels 1, 2 (ρ = 3: no copy); on level 1 the dashed line s = (1 − ϑ″)ζ/2 (Prop renorm (T), ρ = 3).
    Output probes/figs/s994_fig5.{pdf,png}, copied to tex/beam2/fig5.pdf. TrueType fonts (Hexagon)."""
    import shutil
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.patches import Rectangle
    from matplotlib.ticker import MaxNLocator, FuncFormatter
    plt.rcParams.update({'pdf.fonttype': 42, 'mathtext.fontset': 'cm', 'font.size': 7})
    sys.path.insert(0, 'probes')
    cmap = LinearSegmentedColormap.from_list('seq', RAMP); cmap.set_bad('#e0884a')
    c4, c3 = np.load('data/s993_zoom_c4.npz'), np.load('data/s993_zoom_c3.npz')
    fig = plt.figure(figsize=(7.2, 4.3))
    gs = fig.add_gridspec(2, 4, hspace=0.5, wspace=0.42)
    panels = [(gs[0, k], c4, k, 'c4') for k in range(4)] + [(gs[1, 0:2], c3, 1, 'c3'), (gs[1, 2:4], c3, 2, 'c3')]
    for n, (slot, r, k, nm) in enumerate(panels):
        ax = fig.add_subplot(slot)
        L = r['L'][k]; g0, g1, s0, s1 = r['boxes'][k]
        lg = np.where(L > 0, np.log10(np.maximum(L, 1)), np.nan)
        lo, hi = np.nanpercentile(lg, 1), np.nanpercentile(lg, 99.5)
        ax.imshow(lg, origin='lower', aspect='auto', cmap=cmap, norm=Normalize(lo, max(hi, lo + 1)),
                  interpolation='nearest', extent=(g0, g1, s0, s1), rasterized=True)
        nxt = [r['boxes'][k + 1]] if k + 1 < len(r['L']) else []
        if nm == 'c4' and k == 0: nxt.append(c3['boxes'][1])
        for j, b in enumerate(nxt):
            ax.add_patch(Rectangle((b[0], b[2]), b[1] - b[0], b[3] - b[2], fill=False, ec='#c0392b', lw=1.0,
                                   ls='-' if j == 0 else '--'))
        if nm == 'c3' and k == 1:                       # Prop renorm (T), rho = 3: climbers below (1 - t'')zeta/2
            G = np.linspace(g0, g1, 400); th = 4 * (0.5 - G); zeta = 1 - th; t2 = 1 / (1 / th - 1) - 3
            ax.plot(G, (1 - t2) * zeta / 2, color='white', lw=0.9, ls='--')
        for side in ('top', 'right'): ax.spines[side].set_visible(False)
        ax.xaxis.set_major_locator(MaxNLocator(3)); ax.yaxis.set_major_locator(MaxNLocator(4))
        if (nm, k) in (('c4', 2), ('c4', 3), ('c3', 2)):
            gm = (g0 + g1) / 2; e = int(np.floor(np.log10(g1 - g0)))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _p, gm=gm, e=e: '%+.1f' % ((v - gm) / 10 ** e)))
            ax.set_xlabel(r'$(G - %.7f)\cdot 10^{%d}$' % (gm, -e))
        else:
            ax.set_xlabel(r'$G$')
        if n in (0, 4): ax.set_ylabel(r'$s$')
        lab = (r'(a) $\vartheta = [0; 1, 4, 1, 4, \dots]$, level %d' if nm == 'c4' else
               r'(b) $\vartheta = [0; 1, 3, \dots]$, level %d') % k
        ax.set_title(lab if (n in (0, 4)) else 'level %d' % k, loc='left', fontsize=7)
    for ext in ('pdf', 'png'):
        fig.savefig('figs/s994_fig5.' + ext, dpi=200, bbox_inches='tight')
    print('wrote figs/s994_fig5.{pdf,png}')


if __name__ == '__main__' and sys.argv[1] == 'paper':
    paper_fig()
