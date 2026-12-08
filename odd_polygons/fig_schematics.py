"""[Deposit] the figures fig_thmA.pdf, fig_cut.pdf, fig_omega.pdf. Paper: "Non-periodic perpendicular billiards in rational polygons of every odd denominator N >= 15". Research name: probes/s1077_fig_schematics.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under odd_polygons/) and this paragraph. Run through run_all.py; the usage lines below are the research repo's. Bracketed IDs and section marks (§sNNN) refer to the project's internal ledgers.

s1077 (`s1075-a`, referee A R22(a), (b), (e)): three schematic figures for paper O (tex/oddpoly/oddpoly.tex).

  fig_thmA  — proof of Prop. 3.1 (the length criterion): a free component W with swapped frontier connections γ (W on its left)
              and γ' (W on its right), invariant cylinders K beyond them (a vertical arc crossing each), and ι(W) with ι(γ) on its
              boundary: ι maps the left side of γ to the left side of ι(γ) (Lemma 2.4), so ι(γ) has ι(W) on its left, not W.
  fig_cut   — §7.1: (a) the corner cut at V (wedge Λ, cut PR with angles (a, β, γ)π/N, the balls B(V, Ms) ⊂ B(V, ρ));
              (b) a cylinder D of T with a boundary component Γ, cone points over V (filled) and other cone points (open), one
              V-arc highlighted containing a blocked connection (crossed by a vertical arc), and a leaf at offset y alongside it,
              which meets that vertical arc (the proof of Theorem 7.3 (iv)).
  fig_omega — §7.2, Lemmas 7.6–7.8 for c = 2, N = 7: three copies of a cap about O (ψ ∈ [−cπ/N, 2cπ/N], an interval < π), the
              real sides on the rays ψ ∈ (cπ/N)Z, the virtual-side copies with feet at ψ ∈ (2cπ/N)Z, and a chord symmetric about
              ψ_F = cπ/N meeting the real-side copy there at a right angle at F.
CONTROLS (asserted): fig_omega — the chord's direction is an odd multiple of π/2N; its foot lies on the real-side ray ψ = cπ/N,
strictly inside the copy (|OF| < |OV|); both chord ends lie on the virtual-side copies, inside their ψ-ranges; the vertex angle
of Ω at a copy of V is π − 2cπ/N. fig_cut — the cut triangle has angles (a, β, γ)π/N and |VP| = s sin γ, |VR| = s sin β (law of
sines). Not pre-registered: figures. PRIOR ART: probes/s1076_fig_ear.py, probes/s956_figures.py (style). DATA: none.
Output: figs/fig_{thmA,cut,omega}.pdf, copied to tex/oddpoly/fig_{thmA,cut,omega}.pdf.
Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1077_fig_schematics.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = odd_polygons/)
import cmath
import math
import os
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                       # noqa: E402
from matplotlib.patches import Polygon, Circle, FancyArrowPatch  # noqa: E402

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["mathtext.fontset"] = "cm"
plt.rcParams["font.size"] = 8

FREE = '#f6d5c8'
INV = '#dbe8f5'
CUT = '#f3e6d0'
OUT = 'figs'


def arrow(ax, a, b, **kw):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle='-|>', mutation_scale=7, lw=kw.pop('lw', 0.9), **kw))


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    fig.savefig(f'{OUT}/fig_{name}.pdf', bbox_inches='tight', pad_inches=0.02)
    fig.savefig(f'{OUT}/fig_{name}.png', dpi=160, bbox_inches='tight', pad_inches=0.02)
    plt.close(fig)


# ---------------------------------------------------------------------------------------------------------------- fig_thmA
def fig_thmA():
    fig, ax = plt.subplots(figsize=(6.0, 1.9))
    ax.set_aspect('equal'); ax.axis('off')

    def band(x0, y0, w, h, color, label, lx=None):
        ax.add_patch(Polygon([(x0, y0), (x0 + w, y0), (x0 + w, y0 + h), (x0, y0 + h)], closed=True, fc=color, ec='none'))
        ax.text(x0 + (lx if lx is not None else w / 2), y0 + h / 2, label, ha='center', va='center')

    # left column: K / W / K
    band(0, 1.4, 3.2, 0.7, INV, r'$\mathcal{K}$', lx=2.6)
    band(0, 0.7, 3.2, 0.7, FREE, r'$W$ (free)')
    band(0, 0.0, 3.2, 0.7, INV, r'$\mathcal{K}$', lx=2.6)
    for y, lab in [(1.4, r'$\gamma$'), (0.7, r"$\gamma'$")]:
        ax.plot([0.15, 3.05], [y, y], 'k', lw=1.1)
        arrow(ax, (1.2, y), (1.75, y), color='k')
        ax.plot([0.15, 3.05], [y, y], 'ko', ms=2.2)
        ax.text(0.45, y + 0.08, lab, va='bottom')
    # vertical arcs crossing the invariant cylinders
    for x, y0, y1 in [(0.9, 1.62, 1.98), (0.9, 0.12, 0.48)]:      # vertical arcs inside K, ending at cone points
        ax.plot([x, x], [y0, y1], color='#2a6fb0', lw=1.0, ls=(0, (2, 1.5)))
        ax.plot([x, x], [y0, y1], 'o', color='#2a6fb0', ms=2.2)
    ax.text(0.98, 1.75, r'$\mathrm{Fix}(\iota)$', color='#2a6fb0', fontsize=7, va='center')
    # right column: K / iota W / K
    X0 = 4.4
    band(X0, 1.4, 3.2, 0.7, INV, r'$\mathcal{K}$', lx=0.6)
    band(X0, 0.7, 3.2, 0.7, FREE, r'$\iota(W)$')
    band(X0, 0.0, 3.2, 0.7, INV, r'$\mathcal{K}$', lx=0.6)
    for y, lab in [(1.4, r'$\iota(\gamma)$'), (0.7, r"$\iota(\gamma')$")]:
        ax.plot([X0 + 0.15, X0 + 3.05], [y, y], 'k', lw=1.1)
        arrow(ax, (X0 + 1.2, y), (X0 + 1.75, y), color='k')
        ax.plot([X0 + 0.15, X0 + 3.05], [y, y], 'ko', ms=2.2)
        ax.text(X0 + 2.2, y + 0.08, lab, va='bottom')
    # iota arrow
    ax.annotate('', xy=(X0 - 0.15, 1.05), xytext=(3.35, 1.05),
                arrowprops=dict(arrowstyle='<|-|>', lw=0.8, color='0.3', mutation_scale=7))
    ax.text((3.35 + X0 - 0.15) / 2, 1.13, r'$\iota$', ha='center', va='bottom', color='0.3')
    ax.text(3.8, -0.25, r'flow direction $\omega$ $\rightarrow$', ha='center', va='top', fontsize=7)
    ax.set_xlim(-0.1, X0 + 3.3); ax.set_ylim(-0.45, 2.15)
    save(fig, 'thmA')


# ---------------------------------------------------------------------------------------------------------------- fig_cut
def fig_cut():
    N, a, beta, gamma, s = 7, 2, 2, 3, 1.0
    assert a + beta + gamma == N
    A, B, G = a * math.pi / N, beta * math.pi / N, gamma * math.pi / N
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.2, 2.3), gridspec_kw=dict(width_ratios=[1, 1.55]))
    for ax in (ax1, ax2):
        ax.set_aspect('equal'); ax.axis('off')
    # (a) wedge at V = origin, bisector along +x
    u0, u1 = cmath.exp(-1j * A / 2), cmath.exp(1j * A / 2)
    P, R = s * math.sin(G) * u0, s * math.sin(B) * u1
    # law-of-sines control: |PR| = s sin a, angles at P, R are beta, gamma
    assert abs(abs(R - P) - s * math.sin(A)) < 1e-12
    angP = abs(cmath.phase((0 - P) / (R - P)))
    assert abs(angP - B) < 1e-12
    L = 2.4
    ax1.add_patch(Polygon([(P.real, P.imag), (L * u0.real, L * u0.imag), (L * u1.real, L * u1.imag), (R.real, R.imag)],
                          closed=True, fc=INV, ec='none'))
    ax1.add_patch(Polygon([(0, 0), (P.real, P.imag), (R.real, R.imag)], closed=True, fc=CUT, ec='none', hatch='////', lw=0))
    ax1.plot([0, L * u0.real], [0, L * u0.imag], 'k', lw=0.9)
    ax1.plot([0, L * u1.real], [0, L * u1.imag], 'k', lw=0.9)
    ax1.plot([P.real, R.real], [P.imag, R.imag], 'k', lw=1.3)
    for z, lab, off in [(0, r'$V$', (-0.17, 0)), (P, r'$P$', (0.02, -0.17)), (R, r'$R$', (0.0, 0.08))]:
        ax1.plot([z.real], [z.imag], 'ko', ms=2.5)
        ax1.text(z.real + off[0], z.imag + off[1], lab)
    rho, Ms = 2.05, max(math.sin(B), math.sin(G)) * s
    ax1.add_patch(Circle((0, 0), Ms, fill=False, ls=(0, (2, 1.5)), lw=0.7, ec='0.35'))
    ax1.add_patch(Circle((0, 0), rho, fill=False, ls=(0, (4, 2)), lw=0.7, ec='0.35'))
    ax1.text(Ms * 0.62, -Ms * 0.98, r'$B(V, Ms)$', fontsize=7, color='0.3', ha='left')
    ax1.text(rho * 0.70, -rho * 0.80, r'$B(V, \rho)$', fontsize=7, color='0.3')
    ax1.text(1.55, 0.0, r'$\Pi_s$', ha='center', va='center')
    ax1.set_title(r'(a) the cut $VPR$', fontsize=8)
    ax1.set_xlim(-0.35, 2.4); ax1.set_ylim(-1.75, 1.75)
    # (b) cylinder D with boundary component Gamma (bottom), cone points over V filled, others open
    W, H = 6.0, 1.3
    ax2.add_patch(Polygon([(0, 0), (W, 0), (W, H), (0, H)], closed=True, fc=INV, ec='none'))
    ax2.plot([0, W], [0, 0], 'k', lw=1.0); ax2.plot([0, W], [H, H], 'k', lw=1.0)
    ax2.text(W / 2, H + 0.08, r'cylinder $D$ of $T$', ha='center', va='bottom', fontsize=7)
    pts = [(0.4, 'V'), (1.3, 'o'), (2.3, 'o'), (3.6, 'V'), (4.6, 'o'), (5.6, 'V')]
    xa, xb = 0.4, 3.6
    ax2.plot([xa, xb], [0, 0], color='#c0392b', lw=3.0, solid_capstyle='butt', zorder=1)
    for x, kind in pts:
        if kind == 'V':
            ax2.plot([x], [0], 'ko', ms=4, zorder=3)
        else:
            ax2.plot([x], [0], 'o', mfc='white', mec='k', ms=4, zorder=3)
    ax2.text(xa, -0.14, r'$V$', ha='center', va='top', fontsize=7)
    ax2.text(xb, -0.14, r'$V$', ha='center', va='top', fontsize=7)
    ax2.text(5.6, -0.14, r'$V$', ha='center', va='top', fontsize=7)
    ax2.text(2.95, -0.30, r'a $V$-arc $A$', color='#c0392b', ha='center', va='top', fontsize=7)
    ax2.text(-0.12, 0, r'$\Gamma$', ha='right', va='center')
    # blocked connection [1.3, 2.3] crossed by a vertical arc at its midpoint m
    m = 1.8
    ax2.plot([m, m], [-0.45, 0.95], color='#2a6fb0', lw=1.0, ls=(0, (2, 1.5)))
    ax2.plot([m], [0], 'o', color='#2a6fb0', ms=2.5, zorder=4)
    ax2.text(m + 0.06, 0.98, r'vertical arc', color='#2a6fb0', fontsize=7, va='bottom')
    ax2.text(m + 0.05, 0.05, r'$m_\gamma$', color='#2a6fb0', fontsize=7, va='bottom')
    # leaf at offset y alongside the V-arc
    y = 0.32
    ax2.plot([0.05, W - 0.05], [y, y], color='0.25', lw=0.8, ls=(0, (5, 2)))
    arrow(ax2, (2.6, y), (3.0, y), color='0.25', lw=0.8)
    ax2.annotate('', xy=(4.15, y), xytext=(4.15, 0), arrowprops=dict(arrowstyle='<->', lw=0.6, mutation_scale=5))
    ax2.text(4.22, y / 2, r'$y$', fontsize=7, va='center')
    ax2.plot([m], [y], 'x', color='#c0392b', ms=5, mew=1.2, zorder=5)
    ax2.text(0.6, 0.62, r'blocked connection $\gamma \subset A$', fontsize=7)
    ax2.annotate('', xy=(1.55, 0.02), xytext=(1.2, 0.58), arrowprops=dict(arrowstyle='->', lw=0.5, mutation_scale=5))
    ax2.set_title(r'(b) a $V$-arc and a leaf at offset $y$', fontsize=8)
    ax2.set_xlim(-0.35, W + 0.1); ax2.set_ylim(-0.75, H + 0.35)
    save(fig, 'cut')


# ---------------------------------------------------------------------------------------------------------------- fig_omega
def fig_omega():
    N, c = 7, 2
    t = c * math.pi / N                     # cap angle at O
    OB = 1.0
    OV = OB / math.cos(t)                   # |OV|, V the other acute vertex
    fig, ax = plt.subplots(figsize=(3.4, 3.0))
    ax.set_aspect('equal'); ax.axis('off')
    # three copies: psi in [-t, 0], [0, t], [t, 2t]; copy j (j = -1, 0, 1) has its B at psi = 2t*round, V at odd multiples
    copies = [(-t, 0.0), (0.0, t), (t, 2 * t)]
    for k, (p0, p1) in enumerate(copies):
        # the B-end is the endpoint at an even multiple of t, the V-end at an odd multiple
        pB = p0 if round(p0 / t) % 2 == 0 else p1
        pV = p1 if pB == p0 else p0
        Bz, Vz = OB * cmath.exp(1j * pB), OV * cmath.exp(1j * pV)
        ax.add_patch(Polygon([(0, 0), (Bz.real, Bz.imag), (Vz.real, Vz.imag)], closed=True,
                             fc=INV if k == 1 else '#eef3f9', ec='none'))
        ax.plot([Bz.real, Vz.real], [Bz.imag, Vz.imag], color='0.45', lw=0.8, ls=(0, (3, 1.5)))   # virtual side copy
    for j in range(-1, 3):                  # real sides on the rays psi = j t
        z = (OB if j % 2 == 0 else OV) * cmath.exp(1j * j * t)
        ax.plot([0, z.real], [0, z.imag], 'k', lw=0.9)
    for j in (0, 2):
        z = OB * cmath.exp(1j * j * t)
        ax.text(z.real - 0.05, z.imag + 0.04, r'$B$' if j == 0 else r"$B'$", fontsize=7, ha='right', va='bottom')
    for j in (-1, 1):
        z = OV * cmath.exp(1j * j * t)
        ax.plot([z.real], [z.imag], 'ko', ms=2.5)
        ax.text(z.real - 0.06, z.imag, r'$V$', fontsize=7, ha='right', va='center')
    # control: angle of Omega at the V copy at psi = t is pi - 2t
    Vz = OV * cmath.exp(1j * t)
    e1, e2 = OB - Vz, OB * cmath.exp(2j * t) - Vz
    assert abs(abs(cmath.phase(e2 / e1)) - (math.pi - 2 * t)) < 1e-12
    # symmetric chord, perpendicular to psi_F = t at distance d
    psiF, d = t, 0.85
    F = d * cmath.exp(1j * psiF)
    assert d < OV
    dirz = cmath.exp(1j * (psiF + math.pi / 2))
    k = (psiF + math.pi / 2) / (math.pi / (2 * N))
    assert abs(k - round(k)) < 1e-9 and round(k) % 2 == 1         # direction in C
    # ends: intersect with the virtual side copies with feet at psi = 0 and psi = 2t (lines Re(z e^{-i f}) = OB)
    ends = []
    for foot in (0.0, 2 * t):
        nf = cmath.exp(1j * foot)
        # F + s dirz on line {Re(z conj(nf)) = OB}
        a_ = (F * nf.conjugate()).real
        b_ = (dirz * nf.conjugate()).real
        sp = (OB - a_) / b_
        z = F + sp * dirz
        ps = cmath.phase(z)
        assert foot - t - 1e-12 <= ps <= foot + t + 1e-12          # inside that copy's psi-range
        ends.append(z)
    ax.plot([ends[0].real, ends[1].real], [ends[0].imag, ends[1].imag], color='#c0392b', lw=1.4)
    arrow(ax, (ends[0].real, ends[0].imag), ((ends[0] + 0.35 * (ends[1] - ends[0])).real, (ends[0] + 0.35 * (ends[1] - ends[0])).imag),
          color='#c0392b', lw=1.0)
    ax.plot([F.real], [F.imag], 'o', color='#c0392b', ms=3)
    ax.text(F.real + 0.04, F.imag + 0.04, r'$F$', color='#c0392b')
    ax.plot([0, F.real], [0, F.imag], color='#c0392b', lw=0.5, ls=':')
    ax.plot([0], [0], 'ko', ms=2.5)
    ax.text(-0.04, -0.04, r'$O$', ha='right', va='top')
    for j, lab in [(-1, r'$\psi=-c\pi/N$'), (0, r'$\psi=0$'), (1, r'$\psi_F=c\pi/N$'), (2, r'$\psi=2c\pi/N$')]:
        z = ((OB if j % 2 == 0 else OV) + 0.30) * cmath.exp(1j * j * t)
        ax.text(z.real, z.imag, lab, fontsize=6.5, ha='center', va='center', color='0.3')
    ax.text(0.33, 0.06, r'$Y$', fontsize=8)
    ax.set_xlim(-0.9, 2.0); ax.set_ylim(-1.65, 1.75)
    save(fig, 'omega')


if __name__ == '__main__':
    fig_thmA(); fig_cut(); fig_omega()
    print('wrote tex/oddpoly/fig_thmA.pdf, fig_cut.pdf, fig_omega.pdf')
