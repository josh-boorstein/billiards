"""[Deposit] Figure 1 (glue_tiling.pdf; fig_tiling.pdf in the paper): Lemma 2.3 at the (ST) point theta* = 1/4, G* = 7/16, in the limit alpha
-> 0, at e* and at e* + 0.004 (asserted: the ends meet at e*; the drawn gap equals |T| from the word). Paper: "Irrational right
triangles with finitely many perpendicular beams: the angle equations of a continued-fraction class are matrix products" (the
gluing note, in preparation). Research name: probes/s1115_fig_tiling.py, copied verbatim except imports (deposit names), the
output paths (figs/ under irrational_beams/; no copy into the paper's source tree) and this paragraph. Run through run_glue.py.

s1115 — gluing note referee R11 (a): figure for Lemma lem:tiling (the tiling form) at G* = 7/16 (theta* = [0; 3, 1] = 1/4, the (ST) point j = 4 of Example ex:ST; equal cell widths).

In the limit alpha -> 0 (the limit calculus) every cell D_j of T_G at e is symmetric about half its reversal centre
rho_j(e) = -2 sum_nu (-1)^nu x_nu, x_nu = k1_nu e + k2_nu (glue Lemma lem:centre at alpha -> 0). Top row, e = e*: telescoping
down from s = 1 (hi_j = rho_j - lo_j, lo_{j+1} = hi_j) the cells tile the leg and meet the bottom end s = 0 of the gluing cell D_0.
Bottom row, e = e* + delta: D_0 is drawn as its own symmetric interval [0, rho_0]; the cells telescoped from the top no longer
meet it, and the overlap (hatched) has length |T|.
CONTROLS (asserted): at e* the ends meet exactly (Fraction arithmetic) and every cell has positive width; at e* + delta the drawn
  gap equals T(e) = -1 - 2 sum v x computed from the glue word V = f^4(0) independently (probes/s1115_glue_e2.word_m1),
  up to the sign of Lemma lem:tiling.
Not pre-registered: a figure.  PRIOR ART: no figure of the tiling form exists (glue had none; beamcorr fig_kink shows cells in the
  (s, e) plane, not the telescoping).  DATA: none (cell words from probes/s1106_gluing_product.cell_words, exact).
Output: tex/glue/fig_tiling.pdf (TrueType fonts).
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1115_fig_tiling.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
from fractions import Fraction as Fr

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt
import sympy as sp

from glue_product import cell_words
from glue_e2 import word_m1, z

DIGITS = [3, 1]
DELTA = Fr(1, 250)


def centre(W, e):
    return -2 * sum((-1) ** i * (k1 * e + k2) for i, (k1, k2) in enumerate(W, 1))


def telescope(words, e):
    """from the top: [(lo_j, hi_j)] for j >= 1 and the top-telescoped upper end of D_0."""
    N = len(words); rho = [centre(W, e) for W in words]
    ends = {}; hi = Fr(1)
    for j in range(N - 1, 0, -1):
        lo = rho[j] - hi; ends[j] = (lo, hi); hi = lo
    return rho, ends, hi


def T_word(e):
    Vk = word_m1(DIGITS); s = Fr(0)
    for k, Pk in Vk.items():
        for (l,), v in sp.Poly(Pk, z).terms(): s += int(v) * (k * e + 2 * l)
    return -1 - 2 * s


def main():
    G, words = cell_words(DIGITS)
    estar = 2 * G; N = len(words)
    rho, ends, hi0 = telescope(words, estar)
    assert hi0 == rho[0] - 0, 'at e* the telescoping must meet the bottom end'
    assert all(b > a for a, b in ends.values()) and hi0 > 0
    e1 = estar + DELTA
    rho1, ends1, hi01 = telescope(words, e1)
    gap = hi01 - rho1[0]
    assert abs(gap) == abs(T_word(e1)), (gap, T_word(e1))
    print(f'G* = {G}, cells {[len(w) for w in words]}; gap at e*+{DELTA} = {gap} = +-T ({T_word(e1)})')

    cols = ['#d9a441', '#6a9fd4', '#8cc084', '#c98bb9']
    fig, axs = plt.subplots(2, 1, figsize=(7.2, 2.9), sharex=True, gridspec_kw=dict(hspace=0.55))
    for ax, (rh, en, h0, lab) in zip(axs, [(rho, ends, hi0, r'$e = e^*$'),
                                            (rho1, ends1, hi01, r"$e = e^* + 0.004$")]):
        segs = dict(en); segs[0] = (Fr(0), rh[0])   # D_0 drawn as its own symmetric interval [0, rho_0]
        for j in range(N):
            a, b = (float(x) for x in segs[j])
            ax.add_patch(plt.Rectangle((a, 0), b - a, 1, color=cols[j], alpha=0.75, lw=0))
            mid = float(rh[j]) / 2
            ax.plot([mid, mid], [-0.22, 0.12], color='k', lw=0.9)   # s1116 referee B17: centre ticks as notches, clear of the labels
            ax.plot([mid, mid], [0.88, 1.22], color='k', lw=0.9)
            name = r'$D_{%d}$' % j + (' (gluing)' if j == 0 else '')
            ax.text((a + b) / 2, 0.5, name + '\n%d hits' % len(words[j]), ha='center', va='center', fontsize=7)
            ax.annotate('', xy=(b, 1.35), xytext=(a, 1.35),
                        arrowprops=dict(arrowstyle='<->', color='0.35', lw=0.7, connectionstyle='arc3,rad=-0.25'))
        if lab.startswith(r'$e = e^* +'):
            r0 = float(rh[0])
            ax.add_patch(plt.Rectangle((min(r0, float(h0)), -0.25), abs(float(h0) - r0), 1.5, facecolor='none', edgecolor='#d62728',
                                       hatch='////', lw=0.8))
            ax.annotate(r'$|T|$', xy=((r0 + float(h0)) / 2, -0.25), xytext=((r0 + float(h0)) / 2 + 0.04, -0.75),
                        fontsize=8, color='#d62728', arrowprops=dict(arrowstyle='-', color='#d62728', lw=0.6))
        ax.set_ylim(-0.9, 1.9); ax.set_yticks([]); ax.set_title(lab, fontsize=8, loc='left')
        for sp_ in ('left', 'right', 'top'): ax.spines[sp_].set_visible(False)
    axs[-1].set_xlim(0, 1); axs[-1].set_xlabel(r'launch height $s$ on the leg', fontsize=8)
    axs[-1].tick_params(labelsize=7)
    fig.savefig('figs/glue_tiling.pdf', bbox_inches='tight')
    fig.savefig('figs/glue_tiling.png', dpi=140, bbox_inches='tight')


if __name__ == '__main__':
    main()
