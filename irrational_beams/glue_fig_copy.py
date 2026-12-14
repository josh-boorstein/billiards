"""[Deposit] Figure 3 (glue_copy.pdf; fig_copy.pdf in the paper): the proof of Theorem 1 at theta* = [0; 1, 4, 2, 1] = 13/16 -- the rung and
the copy of the leg of G'' (theta'' = 1/3) under s = zeta s'', zeta = 3/16, with pairs multiplied by B Z (asserted, exact;
control: without Z^{m_1} every copied pair is wrong). Paper: "Irrational right triangles with finitely many perpendicular beams:
the angle equations of a continued-fraction class are matrix products" (the gluing note, in preparation). Research name:
probes/s1116_fig_block.py (named for the paper's figure here; Figure 2 of the paper is TikZ, no code), copied verbatim except
imports (deposit names), the output paths (figs/ under irrational_beams/; no copy into the paper's source tree) and this
paragraph. Run through run_glue.py.

s1116 — gluing note referee B16 (i): figure for the proof of Theorem 1 (glue fig:copy) — the leg of G* is c_1 rungs above
a rescaled copy of the leg of G'', and the copy's pairs are those of G'' multiplied by B^{c_1} Z^{m_1}.

Point: theta* = [0; 1, 4, 2, 1] = 13/16 (c_1 = 1, m_1 = 1, c_3 = 2, m_2 = 0), G* = 1/2 - theta*/4 = 19/64; zeta = 1 - c_1 theta*
= 3/16; G'' has theta'' = [0; 2, 1] = 1/3, G'' = 5/12. Cells and their step sequences from probes/s1106_gluing_product.cell_words
(exact limit calculus), cell ends by telescoping the reversal centres at e* (glue Lemma lem:tiling, alpha -> 0).
CONTROLS (asserted): (1) the top c_1 cells are the rungs (1 - (i+1)theta*, 1 - i theta*) with pairs B^i u; (2) the cells below
  are zeta times the cells of G'', in order, and each pair equals B^{c_1} Z^{m_1} times the pair of the matching cell of G''
  (exact, sympy in z); (3) the same with Z^{m_1} dropped FAILS (control fires).
Not pre-registered: a figure.  PRIOR ART: glue had no picture of the copy (TGIII Fig. selfsim shows the copy of cut points, not
  pairs).  DATA: none.
Output: tex/glue/fig_copy.pdf (TrueType fonts).
Run: PYTHONPATH=.:engine:archive/scripts_2026-07:archive/scripts_2026-08:probes .venv/bin/python3.13 probes/s1116_fig_block.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
from fractions import Fraction as Fr

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt
import sympy as sp

from glue_product import cell_words, pair
from glue_fig_tiling import centre

z = sp.symbols('z')
B = sp.Matrix([[-(1 + 3 * z), -2 * z * (1 + z)], [2 * (1 + z), z * (z + 3)]]) / (z - 1)
Z = sp.diag(1, z)
u = sp.Matrix([1, -1])
DIG, DIG2 = [1, 4, 2, 1], [2, 1]
C1, M1 = 1, 1


def cells(digits):
    G, words = cell_words(digits)                 # bottom -> top
    e = 2 * G; rho = [centre(W, e) for W in words]
    ends = []; hi = Fr(1)
    for j in range(len(words) - 1, -1, -1):
        lo = rho[j] - hi; ends.append((lo, hi)); hi = lo
    assert hi == 0, hi                            # the telescoped ends meet s = 0 at e*
    ends = ends[::-1]
    P = [sp.Matrix([sp.expand(x) for x in pair(W, z)]) for W in words]
    return G, ends, P


def main():
    G, ends, P = cells(DIG)
    G2, ends2, P2 = cells(DIG2)
    th = 2 - 4 * G
    zeta = 1 - C1 * th
    N, N2 = len(ends), len(ends2)
    assert N == C1 + N2, (N, N2)
    for i in range(C1):                           # rungs from the top
        j = N - 1 - i
        assert ends[j] == (1 - (i + 1) * th, 1 - i * th)
        assert sp.simplify(P[j] - B ** i * u) == sp.zeros(2, 1)
    M = B ** C1 * Z ** M1; bad = 0
    for j in range(N2):
        assert ends[j] == (zeta * ends2[j][0], zeta * ends2[j][1])
        assert sp.simplify(P[j] - M * P2[j]) == sp.zeros(2, 1)
        bad += sp.simplify(P[j] - B ** C1 * P2[j]) != sp.zeros(2, 1)
    assert bad == N2                              # control: without Z^{m_1} every copied pair is wrong
    print('G* = %s, theta* = %s, zeta = %s; G\'\' = %s; rungs and copy verified, control fires %d/%d' % (G, th, zeta, G2, bad, N2))

    cols = ['#e3b96f', '#8fb4dc', '#a8cfa1', '#d6a7c9']
    fig, axs = plt.subplots(2, 1, figsize=(7.2, 2.9))
    lab2 = ['$B^2u$', '$Bu$', '$u$']
    # top: the leg of G*
    ax = axs[0]
    for j, (a, b) in enumerate(ends):
        ax.add_patch(plt.Rectangle((float(a), 0), float(b - a), 1, color=cols[j], alpha=0.8, lw=0))
    ax.text(float((ends[-1][0] + ends[-1][1]) / 2), 0.5, 'rung: $u$', ha='center', va='center', fontsize=8)
    ax.text(-0.01, 1.35, r"$G^*$: $\vartheta^* = [0; 1, 4, 2, 1] = \frac{13}{16}$", fontsize=8, ha='left')
    ax.plot([0, float(zeta)], [-0.12, -0.12], color='k', lw=0.8)
    ax.text(float(zeta) / 2, -0.55, r'$(0, \zeta)$, $\zeta = \frac{3}{16}$', ha='center', fontsize=7)
    for (a, b) in ends:
        ax.plot([float(a)] * 2, [0, 1], color='w', lw=0.8)
    # bottom: the leg of G'' (the copy, magnified)
    ax2 = axs[1]
    for j, (a, b) in enumerate(ends2):
        ax2.add_patch(plt.Rectangle((float(a), 0), float(b - a), 1, color=cols[j], alpha=0.8, lw=0))
        ax2.text(float((a + b) / 2), 0.5, lab2[j] + r'  $\mapsto$  $BZ\,$' + lab2[j], ha='center', va='center', fontsize=8)
        ax2.plot([float(a)] * 2, [0, 1], color='w', lw=0.8)
    ax2.text(-0.01, -0.45, r"$G''$: $\vartheta'' = [0; 2, 1] = \frac{1}{3}$, its leg magnified by $s = \zeta s''$; pairs multiplied by $B^{c_1}Z^{m_1} = BZ$",
             fontsize=8, ha='left')
    for x0, x1 in ((0, 0), (float(zeta), 1)):
        fig.add_artist(matplotlib.patches.ConnectionPatch(xyA=(x0, 0), coordsA=ax.transData, xyB=(x1, 1), coordsB=ax2.transData,
                                                          color='0.45', lw=0.7, ls='--'))
    for a in axs:
        a.set_xlim(-0.01, 1.01); a.set_ylim(-0.7, 1.6); a.axis('off')
    axs[1].set_ylim(-0.7, 1.15)
    fig.savefig('figs/glue_copy.pdf', bbox_inches='tight')
    fig.savefig('figs/glue_copy.png', dpi=140, bbox_inches='tight')


if __name__ == '__main__':
    main()
