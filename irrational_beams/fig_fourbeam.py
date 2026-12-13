"""[Deposit] Figure 5 (fig_fourbeam.pdf): the four-beam family of [FPA, Prop. 4.6] in the gap of Corollary 6.2 -- the leg in panels m = 3..12,
16, 20, 30, 60 and the angles G(m) -> 1/4. Paper: "Non-degenerate finite points of a limit map lift to irrational right triangles
with finitely many perpendicular beams" (in preparation). Research name: probes/s1105_fig_fourbeam.py, copied verbatim except
imports (deposit names), the output path (figs/ under irrational_beams/; no copy into the paper's source tree) and this paragraph.
Run through run_all.py.

s1105 — beamcorr referee A R16 (b) (iii): the four-beam family of [FPA, Prop. 4.6] in the gap of Corollary cor:conv.

A figure, not a measurement.  For m = 3, ..., MMAX the root alpha(m) of (W) in (pi/(2m+1), pi/(2m)) (mpmath, 40 digits), its
G(m) = pi/(2 alpha) - m and the fan end B - 1, B := 2 cot(alpha) sin(pi - 2 m alpha): the leg is tiled by the upper fan (B - 1, 1)
(steps (m, m), 2 hits) and the lower fan (0, B - 1) (steps (m, m-1, (m-2)^4, m-1, m), 8 hits).  (a) the two fans against 1/m, with,
at 1/m = 0, the single cell (0, 1) of T_G at G = 1/4 (2 hits, the corner J = 1); (b) G(m) against 1/m, converging to 1/4.
CONTROLS (asserted): exactly one sign change of (W) on a 2000-point grid of the window at every m; at m = 3, 4 alpha/pi and the inner
fan end equal [FPA]'s table (0.15111091, 0.1248; 0.11684438, 0.0587); 0 < B - 1 < 1 and G(m) in (0, 1/2) throughout.
Not pre-registered: a figure.  PRIOR ART: [FPA] Prop. 4.6, Rem. 4.7 (tex/beamA prop:W, rem:W; its table); probes/s987_beam2_figures.py
(style).  DATA: none.
Output: tex/beamcorr/fig_fourbeam.pdf (copy in probes/figs/).
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1105_fig_fourbeam.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import shutil
from pathlib import Path

from mpmath import mp, mpf, sin, cot, pi, findroot

import figures as B

plt = B.plt
ROOT = Path(__file__).resolve().parent.parent
mp.dps = 40
MMAX = 60


def W(a, m):
    return sin((2 * m + 1) * a) + 3 * sin((2 * m - 1) * a) + 2 * sin((2 * m - 3) * a) - 2 * sin(a) - 3 * sin(3 * a)


def root(m):
    lo, hi = pi / (2 * m + 1), pi / (2 * m)
    N = 2000
    xs = [lo + (hi - lo) * k / N for k in range(1, N)]
    vals = [W(x, m) for x in xs]
    ch = [k for k in range(len(xs) - 1) if vals[k] * vals[k + 1] < 0]
    assert len(ch) == 1, (m, len(ch))
    k = ch[0]
    return findroot(lambda x: W(x, m), (xs[k], xs[k + 1]), solver='bisect')


def main():
    rows = []
    for m in range(3, MMAX + 1):
        a = root(m)
        G = pi / (2 * a) - m
        Bm = 2 * cot(a) * sin(pi - 2 * m * a)
        assert 0 < Bm - 1 < 1 and 0 < G < mpf(1) / 2, (m, Bm, G)
        rows.append((m, float(a / pi), float(G), float(Bm - 1)))
    t = {r[0]: r for r in rows}
    assert abs(t[3][1] - 0.15111091) < 1e-8 and abs(t[3][3] - 0.1248) < 1e-4, t[3]
    assert abs(t[4][1] - 0.11684438) < 1e-8 and abs(t[4][3] - 0.0587) < 1e-4, t[4]

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 2.9), gridspec_kw=dict(wspace=0.32))
    w = 0.0055
    for m, _, G, b in rows:
        if m > 12 and m not in (16, 20, 30, 60):
            continue
        x = 1 / m
        ax.add_patch(plt.Rectangle((x - w / 2, b), w, 1 - b, color=B.BLUE, alpha=0.35, lw=0))
        ax.add_patch(plt.Rectangle((x - w / 2, 0), w, b, color=B.RED, alpha=0.85, lw=0))
    ax.add_patch(plt.Rectangle((-w / 2, 0), w, 1, color=B.INK, alpha=0.8, lw=0))
    ax.text(0.012, 1.03, r'$T_G$ at $1/4$: one cell', fontsize=7.5, color=B.INK, ha='left', va='bottom')
    ax.text(0.2, 0.66, r'$(m, m)$, 2 hits', fontsize=8, color=B.BLUE, ha='center')
    ax.annotate(r'$(m, m-1, (m-2)^4, m-1, m)$, 8 hits', xy=(1 / 3, t[3][3] / 2), xytext=(0.06, 0.3), fontsize=7.5,
                color=B.RED, arrowprops=dict(arrowstyle='-', color=B.RED, lw=0.6))
    ax.set_xlim(-0.01, 1 / 3 + 0.01)
    ax.set_ylim(0, 1.12)
    ax.set_xlabel(r'$1/m$', fontsize=9)
    ax.set_ylabel(r'launch $s$ on $L_1$', fontsize=9)
    ax.set_title(r'(a) the two fans', fontsize=9)
    bx.plot([1 / r[0] for r in rows], [r[2] for r in rows], 'o', ms=2.5, color=B.INK)
    bx.axhline(0.25, color=B.MUTED, lw=0.7, ls='--')
    bx.text(0.005, 0.252, r'$G = 1/4$', fontsize=8, color=B.MUTED, va='bottom')
    bx.set_xlim(-0.01, 1 / 3 + 0.01)
    bx.set_xlabel(r'$1/m$', fontsize=9)
    bx.set_ylabel(r'$G(m) = \pi/(2\alpha) - m$', fontsize=9)
    bx.set_title(r'(b) the angles', fontsize=9)
    for z in (ax, bx):
        z.tick_params(labelsize=8)
        for sp_ in ('top', 'right'):
            z.spines[sp_].set_visible(False)
    out = Path('figs') / 'fig_fourbeam'
    for ext in ('pdf', 'png'):
        fig.savefig(f'{out}.{ext}', dpi=200, bbox_inches='tight')
    sel = [r for r in rows if r[0] in (3, 4, 10, 20, 40, 60)]
    print([(m, round(ap, 8), round(G, 5), round(b, 5), round(b * m * m, 3), round((G - 0.25) * m * m, 4)) for m, ap, G, b in sel])


if __name__ == '__main__':
    main()
