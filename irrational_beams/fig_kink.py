"""[Deposit] Figure 3 (fig_kink.pdf): (a) the kinked gluing cell at the class point G* = 9/92; (b) the gap at the degenerate point 5/28 in
panel m = 12 (control: its least gap against gap_5_28.py's record). Paper: "Non-degenerate finite points of a limit map lift to
irrational right triangles with finitely many perpendicular beams" (in preparation). Research name: probes/s1112_fig_kink.py,
copied verbatim except imports (deposit names), the output path (figs/ under irrational_beams/; no copy into the paper's source
tree) and this paragraph. Run through run_all.py.

s1112 — beamcorr referee B B25 + B26: a two-panel figure for Def 4.1 (non-degeneracy) and for the gap at 5/28.

(a) G* = 9/92 (K = 0, xi* = [5; 9], a point of the class; 6 cells, the most among the K >= 0 class points with q <= 100 that
    close within the cap): the cells of the limit calculus in the (s, e) plane near e* = 9/46, coloured by itinerary (white: not
    closed within the cap), with the designated pair's two zero lines of Lemma 5.1(2): the O-graze s = (K+1)(K+2)e = 2e and the
    A-graze line of slope (K+1)(K+2) + q/2 = 48 through (s_K, e*) = (9/23, 9/46), i.e. s = 48e - 9.
    CONTROL (asserted): at e* every launch closes, 6 cells, and the gluing cell starts at s_K = 9/23.
(b) G* = 5/28 (degenerate): in panel m = 12, the intervals realised by its three own fans (18, 14, 2 hits; shapes from
    data/s979_limit_census_Q60.json, s979_fancalc.fan, exact) as G varies; the two junctions close at different G, so a gap
    remains at every G (Remark rem:gap528). CONTROL: the minimum gap over the window matches data/s1104_gap_5_28.json's m = 12 row.
Not pre-registered: a figure.  PRIOR ART: fig3 (probes/s987_beam2_figures.py, K = -1 only); s1104 gap probe (rows reused as control).
DATA: data/s979_limit_census_Q60.json, data/s1104_gap_5_28.json.
Output: tex/beamcorr/fig_kink.pdf.
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1112_fig_kink.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
import math

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from mpmath import mp, mpf, pi as mpi

import fancalc as FC
import lift_check as L

mp.dps = 40


def calc_word(e, s, cap):
    """vectorised limit calculus at one e over launches s: (closing hit or 0, itinerary hash)."""
    k1 = np.zeros_like(s, dtype=np.int64); k2 = np.zeros_like(s, dtype=np.int64)
    p = s.copy(); out = np.zeros(s.shape, dtype=np.int64); live = np.ones(s.shape, dtype=bool)
    hsh = np.zeros(s.shape, dtype=np.int64)
    for h in range(1, cap + 1):
        g = np.where(p > 0, 1, -1)
        k1n = -k1 + g
        c = k1n * e - k2
        delta = np.floor((c - p) / (2 * g) + 0.5).astype(np.int64)
        k2n = -k2 - 2 * g * delta
        hsh = np.where(live, (hsh * 1000003 + (g + 2) * 101 + delta + 50) % (2 ** 61 - 1), hsh)
        closed = live & (k1n == 0) & (k2n == 0)
        out[closed] = h
        live &= ~closed
        p = -p + 2 * (k1n * e + k2n)
        k1, k2 = k1n, k2n
        if not live.any():
            break
    return out, hsh


def panel_a(ax):
    es0 = 9 / 46
    es = np.linspace(es0 - 0.0025, es0 + 0.0025, 361)
    S0, S1 = 0.30, 0.65
    ss = S0 + (S1 - S0) * (np.arange(1400) + 0.5) / 1400
    sfull = (np.arange(4000) + 0.5) / 4000
    cap = 300
    ctrl, hc = calc_word(es0, sfull, cap)
    assert (ctrl > 0).all(), 'a launch at e* does not close'
    words = sorted(set(hc.tolist()), key=lambda w: sfull[hc == w].min())
    lows = [round(float(sfull[hc == w].min()), 3) for w in words]
    assert len(words) == 6 and any(abs(l - 9 / 23) < 1e-3 for l in lows), lows
    cid = {w: i for i, w in enumerate(words)}
    img = np.full((len(es), len(ss)), -1.0)
    for row, e in enumerate(es):
        out, h = calc_word(e, ss, cap)
        img[row] = [cid.get(w, len(words) + (w % 7)) if o > 0 else np.nan for o, w in zip(out, h)]
    pal = plt.get_cmap('tab20')
    from matplotlib.colors import ListedColormap
    cols = [pal(i % 20) for i in range(len(words) + 7)]
    ax.imshow(np.ma.masked_invalid(img), origin='lower', aspect='auto', extent=(S0, S1, es[0], es[-1]),
              cmap=ListedColormap(cols), vmin=-0.5, vmax=len(cols) - 0.5, interpolation='nearest')
    sl = np.linspace(S0, S1, 200)
    ax.plot(sl, sl / 2, color='k', lw=1.0, label=r'$O$-graze $s = 2e$')
    ax.plot(sl, (sl + 9) / 48, color='k', lw=1.0, ls='--', label=r'$A$-graze, $ds/de = 48$')
    ax.axhline(es0, color='#c0392b', lw=0.7, ls=':')
    ax.set_ylim(es[0], es[-1]); ax.set_xlim(S0, S1)
    ax.set_xlabel(r'launch $s$'); ax.set_ylabel(r'$e = 2G$')
    ax.legend(fontsize=7, loc='upper left', framealpha=0.9)
    ax.set_title(r'(a) $G^* = \frac{9}{92}$: cells near $e^* = \frac{9}{46}$', fontsize=9)
    return len(words), lows


def panel_b(bx):
    shapes = {r['G']: r['shape'] for r in json.load(open('data/limit_census_Q60.json'))}['5/28']
    m = 12
    Ds = [[sg * (m + d) for sg, d in L.expand(tok)] for tok in shapes]
    Gs = np.linspace(0.1700, 0.1790, 181)
    best = None
    ivs_all = []
    for G in Gs:
        al = mpi / (2 * (m + mpf(G)))
        ivs = []
        for D in Ds:
            f = FC.fan(al, D)
            ivs.append(None if (f is None or f.get('empty')) else (float(max(f['lo'], 0)), float(min(f['hi'], 1)), len(D)))
        ivs_all.append(ivs)
        if all(ivs):
            cov = sorted(ivs); x, gap = 0.0, 0.0
            for lo, hi, _ in cov:
                gap += max(0.0, lo - x); x = max(x, hi)
            gap += max(0.0, 1 - x)
            best = gap if best is None else min(best, gap)
    colors = {2: '#4292c6', 14: '#f4a259', 18: '#8cc084'}
    dG = Gs[1] - Gs[0]
    for G, ivs in zip(Gs, ivs_all):
        for iv in ivs:
            if iv:
                lo, hi, n = iv
                bx.add_patch(plt.Rectangle((G - dG / 2, lo), dG, hi - lo, color=colors[n], lw=0))
    for n, c in colors.items():
        bx.plot([], [], color=c, lw=6, label=f'{n} hits')
    bx.set_xlim(Gs[0], Gs[-1]); bx.set_ylim(0.6, 1.0)
    bx.set_xlabel(r'$G$ (panel $m = 12$)'); bx.set_ylabel(r'launch $s$')
    bx.legend(fontsize=7, loc='lower right', framealpha=0.9)
    bx.set_title(r'(b) $G^* = \frac{5}{28}$: its own fans leave a gap', fontsize=9)
    return best


def main():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw=dict(wspace=0.32))
    nwords, lows = panel_a(ax)
    best = panel_b(bx)
    ref = next(r['gap'] for r in json.load(open('data/gap_5_28.json'))['A']['rows'] if r['m'] == 12)
    print(dict(cells_at_estar=nwords, cell_lows=lows, min_gap_m12=best, s1104_min_gap_m12=ref))
    assert best is not None and abs(best - ref) / ref < 0.05, (best, ref)
    fig.savefig('figs/fig_kink.pdf', bbox_inches='tight')
    fig.savefig('figs/fig_kink.png', dpi=130, bbox_inches='tight')


if __name__ == '__main__':
    main()
