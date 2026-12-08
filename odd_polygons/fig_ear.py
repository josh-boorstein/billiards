"""[Deposit] the figure fig_ear.pdf (the ear). Paper: "Non-periodic perpendicular billiards in rational polygons of every odd denominator N >= 15". Research name: probes/s1076_fig_ear.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under odd_polygons/) and this paragraph. Run through run_all.py; the usage lines below are the research repo's. Bracketed IDs and section marks (§sNNN) refer to the project's internal ledgers.

s1076 (`s1076-a`, referee A R22(d); s1077 labels moved for referee B10(c)): the ear figure of paper O §5 (Theorem C's proof by the mirror base).

  (a) S₁(1; x) at x = 0.2 (θ = mx = 0.2 < π/14): the diagonal V0V2 cuts it into the ear E = V0V1V2 (angles π/2 − 3θ, 4θ, π/2 − θ)
      and the isosceles half Δ = V2V3V0 (apex 2x).
  (b) Lemma (mirror base) with n = 4 (k in the code): the copies Δ_0, …, Δ_4 of Δ about V3, the chord entering e_0 at distance u from its V0-end at
      angle kx, symmetric about the axis ℓ, leaving e_4 at distance u from its V2-end; the ears on e_0 and e_4 (shaded).
CONTROLS (asserted): the quadrilateral closes; the chord's exit angle with e_4 equals kx; its exit point is at distance u from the
V2-end of e_4 (to 1e-12); the chord meets each radius between at an interior point.
Not pre-registered: a figure. PRIOR ART: probes/s956_figures.py (style; Fig 2 = S₁(1; π/17)). DATA: none.
Output: figs/fig_ear.pdf (+ .png), copied to tex/oddpoly/fig_ear.pdf.
Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1076_fig_ear.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = odd_polygons/)
import cmath
import math
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                       # noqa: E402

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["mathtext.fontset"] = "cm"
plt.rcParams["font.size"] = 8

M, X = 1, 0.2
TH = M * X
EAR = '#dbe8f5'
HALF = '#f3e6d0'


def quad():
    L = [2 * math.sin(X) * math.cos(TH), 2 * math.sin(X) * math.cos(3 * TH), math.sin(4 * TH), math.sin(4 * TH)]
    ang = [math.pi - (3 * M + 1) * X, 4 * TH, math.pi - (M + 1) * X, 2 * X]
    V, d = [0j], 0.0
    for i in range(3):
        V.append(V[-1] + L[i] * cmath.exp(1j * d))
        d += math.pi - ang[i + 1]
    assert abs(V[3] + L[3] * cmath.exp(1j * d) - V[0]) < 1e-12
    return V


def poly(ax, P, **kw):
    ax.fill([p.real for p in P], [p.imag for p in P], **kw)


def seg(ax, a, b, **kw):
    ax.plot([a.real, b.real], [a.imag, b.imag], **kw)


def panel_a(ax):
    V = quad()
    poly(ax, [V[0], V[1], V[2]], color=EAR, lw=0)
    poly(ax, [V[2], V[3], V[0]], color=HALF, lw=0)
    poly(ax, V + [V[0]], fill=False, ec='k', lw=0.8)
    seg(ax, V[0], V[2], color='k', lw=0.6, ls='--')
    off = [(-0.03, -0.045), (0.0, -0.045), (0.015, -0.005), (-0.06, 0.0)]
    for i, p in enumerate(V):
        ax.annotate(f'$V_{i}$', (p.real + off[i][0], p.imag + off[i][1]), annotation_clip=False)
    g = (V[0] + V[1] + V[2]) / 3
    ax.annotate("$E$", (g.real + 0.005, g.imag - 0.01))
    h = (V[2] + V[3] + V[0]) / 3
    ax.annotate(r'$\Delta$', (h.real - 0.02, h.imag - 0.005))
    ax.set_title('(a)', fontsize=8)


def panel_b(ax, k=4, u=0.3):
    R = 1.0
    a0 = math.pi / 2 - (k + 1) * X
    w = [R * cmath.exp(1j * (a0 + 2 * X * j)) for j in range(k + 2)]
    for j in range(k + 1):
        poly(ax, [0j, w[j], w[j + 1]], color=HALF, lw=0)
        poly(ax, [0j, w[j], w[j + 1], 0j], fill=False, ec='0.45', lw=0.5)
    c = abs(w[1] - w[0])
    # ear on e_j, outward; V0-end = w_j for j even (w_{j+1} is the V2-end)
    def ear_on(j):
        v0, v2 = w[j], w[j + 1]
        e = (v2 - v0) / c
        out = -1j * e if abs(v0 + v2 + (-1j * e) * 0.01) > abs(v0 + v2) else 1j * e
        r0 = c * math.cos(TH) / math.sin(4 * TH)
        a = math.pi / 2 - 3 * TH
        v1 = v0 + r0 * (e * math.cos(a) + out * math.sin(a))
        return v0, v1, v2
    for j in (0, k):
        v0, v1, v2 = ear_on(j)
        poly(ax, [v0, v1, v2], color=EAR, lw=0)
        poly(ax, [v0, v1, v2, v0], fill=False, ec='k', lw=0.6)
    # the chord: enter e_0 at distance u*c from w_0, angle kx with e_0, into the fan
    e0 = (w[1] - w[0]) / c
    inward = 1j * e0 if abs(w[0] + 0.5 * c * e0 + 1j * e0 * 0.01) < abs(w[0] + 0.5 * c * e0) else -1j * e0
    p = w[0] + u * c * e0
    dirn = e0 * math.cos(k * X) + inward * math.sin(k * X)
    ek = (w[k + 1] - w[k]) / c
    # intersect with e_k
    A, B = w[k], w[k + 1]
    den = (dirn.conjugate() * (B - A)).imag
    t = ((A - p).conjugate() * (B - A)).imag / den
    s = ((A - p).conjugate() * dirn).imag / den
    q = p + t * dirn
    assert abs((1 - s) * c - u * c) < 1e-12, (s, u)                     # distance u from the V2-end w_{k+1}
    assert abs(abs(math.atan2((dirn / ek).imag, (dirn / ek).real)) - (math.pi - k * X)) < 1e-12 or \
        abs(abs(math.atan2((dirn / ek).imag, (dirn / ek).real)) - k * X) < 1e-12
    seg(ax, p, q, color='C0', lw=1.1)
    ax.annotate('', xy=(q.real, q.imag), xytext=((0.55 * p + 0.45 * q).real, (0.55 * p + 0.45 * q).imag),
                arrowprops=dict(arrowstyle='->', color='C0', lw=1.0))
    axis = cmath.exp(1j * math.pi / 2)
    seg(ax, -0.06 * axis, 1.12 * axis, color='0.3', lw=0.6, ls=':')
    ax.annotate(r'$\ell$', (0.012, 1.08))
    ax.plot([0], [0], 'ko', ms=2)
    ax.annotate('$V_3$', (0.02, -0.06))
    for j, lab in ((0, '$e_0$'), (k, '$e_4$')):
        mpt = (w[j] + w[j + 1]) / 2
        ax.annotate(lab, (mpt.real * 1.0 + (0.07 if j == 0 else -0.20), mpt.imag - 0.24))
    ax.plot([p.real, q.real], [p.imag, q.imag], 'o', color='C0', ms=2.5)
    ax.annotate('$u$', (p.real - 0.02, p.imag + 0.05), color='C0')
    ax.annotate('$1-u$', (q.real + 0.04, q.imag - 0.10), color='C0')
    ax.set_title('(b)', fontsize=8)


def main():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(5.0, 2.3), gridspec_kw=dict(width_ratios=[1, 1.35]))
    panel_a(ax)
    panel_b(bx)
    for a in (ax, bx):
        a.set_aspect('equal')
        a.axis('off')
        a.margins(0.08)
    for ext in ('pdf', 'png'):
        fig.savefig(f'figs/fig_ear.{ext}', dpi=200, bbox_inches='tight')
    print('ok')


if __name__ == '__main__':
    main()
