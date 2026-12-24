"""[Deposit] TGT, Figure 7 (fig:spine). Run by run_tgt.py. Paper: TGT = "Perpendicular beams in right triangles: above G = 1/4, every
staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on" (in
preparation).
Research name: probes/s1169_fig_spine.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any), the output paths (figs/ under beam_panels/; no copy into the paper's source tree) and this paragraph.

s1169 -- tgt referee B B36(d) (user: add all four figures): the spine descent of Example ex:A on the ratio line.

m = 9, e = sqrt5 - 1, H_max = 3 (Example ex:A). Row 0: the panel ratio kappa_0 < lambda, so the spine takes R. Row 1: rho^(1) and,
at height 1, the T-window rho - lambda < 1/rho_2 and the S-window rho - lambda > rho_3 of Definition def:spine, with rho^(1) in the
gap between them: the spine stops.
CONTROLS (asserted): the figure's numbers are recomputed from the definitions and agree with Example ex:A's printed digits
  (kappa_0 = 1.61634, lambda = 1.97339, rho^(1) = 2.80072, rho^(1) - lambda = 0.82734, 1/rho_2 = 0.68183, rho_3 = 1.29156) to 5e-6;
  Definition def:spine, run as written, returns sigma = R.
Not pre-registered: a figure.  PRIOR ART: Example ex:A (s1153) prints the numbers; no figure.  DATA: none.
Run: .venv/bin/python3.13 probes/s1169_fig_spine.py -> tex/tgt/fig_spine.pdf, data/scratch/s1169/fig_spine.png
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import math
import os

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

M, E, HMAX = 9, math.sqrt(5) - 1, 3
AL = math.pi / (2 * M + E)
LAM = 2 * math.cos(AL)
rho = lambda x: math.sin((x + 1) * AL) / math.sin(x * AL)
k0 = math.sin(E * AL / 2) / math.sin((1 - E / 2) * AL)


def spine(r, hmax):
    out, H = '', 0
    for _ in range(50):
        if r < LAM:
            if H + 1 > hmax:
                return out
            out, r, H = out + 'R', 1 / (LAM - r), H + 1
        elif H <= hmax - 1 and r - LAM < 1 / rho(hmax - H):
            out, r, H = out + 'T', 1 / (r - LAM), H + 1
        elif r - LAM > rho(hmax - H + 1):
            out, r = out + 'S', r - LAM
        else:
            return out
    raise RuntimeError('no stop')


r1 = 1 / (LAM - k0)
printed = {'kappa_0': (k0, 1.61634), 'lambda': (LAM, 1.97339), 'rho1': (r1, 2.80072), 'rho1-lam': (r1 - LAM, 0.82734),
           '1/rho_2': (1 / rho(2), 0.68183), 'rho_3': (rho(3), 1.29156)}
for k, (v, p) in printed.items():
    assert abs(v - p) < 5e-6, (k, v, p)
assert spine(k0, HMAX) == 'R'
print('CONTROLS: Example A digits reproduced; spine =', spine(k0, HMAX))

fig, ax = plt.subplots(figsize=(4.4, 1.35))
XMAX = 4.6
Tw, Sw = (LAM, LAM + 1 / rho(2)), (LAM + rho(3), XMAX)
for yv in (1, 0):
    ax.plot([0, XMAX], [yv, yv], color='0.3', lw=0.6)
    ax.plot([LAM, LAM], [yv - 0.09, yv + 0.09], color='0.3', lw=0.6)
    ax.text(LAM, yv - 0.2, r'$\lambda$', fontsize=7, ha='center', va='top')
ax.text(-0.1, 1, r'$\rho^{(0)} = \kappa_0$', fontsize=7, ha='right', va='center')
ax.text(-0.1, 0, r'$\rho^{(1)}$', fontsize=7, ha='right', va='center')
ax.plot([k0], [1], 'o', color='#c44e52', ms=3)
ax.text(k0, 1.14, r'$\kappa_0 < \lambda$: $R$', fontsize=6.5, ha='center', va='bottom')
ax.add_patch(Rectangle((Tw[0], -0.07), Tw[1] - Tw[0], 0.14, fc='#55a868', alpha=0.5, ec='none'))
ax.add_patch(Rectangle((Sw[0], -0.07), Sw[1] - Sw[0], 0.14, fc='#4c72b0', alpha=0.5, ec='none'))
ax.text(sum(Tw) / 2, 0.12, '$T$', fontsize=7, ha='center', va='bottom')
ax.text(Sw[0] + 0.45, 0.12, '$S$', fontsize=7, ha='center', va='bottom')
ax.plot([r1], [0], 'o', color='#c44e52', ms=3)
ax.text(r1, -0.15, 'stop', fontsize=6.5, ha='center', va='top', color='#c44e52')
ax.add_patch(FancyArrowPatch((k0, 0.93), (r1, 0.08), arrowstyle='->', mutation_scale=6, lw=0.6, color='#c44e52',
                             connectionstyle='arc3,rad=0.15'))
ax.text((k0 + r1) / 2 + 0.25, 0.55, r'$\rho \mapsto 1/(\lambda - \rho)$', fontsize=6, ha='left', va='center')
ax.text(XMAX, -0.2, r'$\rho$', fontsize=7, ha='right', va='top')
ax.set_xlim(-1.3, XMAX)
ax.set_ylim(-0.45, 1.45)
ax.axis('off')
fig.tight_layout()
fig.savefig('figs/fig_spine.pdf', bbox_inches='tight')
fig.savefig('figs/fig_spine.png', dpi=220, bbox_inches='tight')
print('-> figs/fig_spine.pdf, figs/fig_spine.png')
