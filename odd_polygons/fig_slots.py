"""[Deposit] the figure fig_slots.pdf. Paper: "Non-periodic perpendicular billiards in rational polygons of every odd denominator N >= 15". Research name: probes/s1078_fig_slots.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under odd_polygons/) and this paragraph. Run through run_all.py; the usage lines below are the research repo's. Bracketed IDs and section marks (§sNNN) refer to the project's internal ledgers.

s1078 (paper O referee B, B9(ii)): slots, prongs and a swapped pair, drawn in Π_17 = S_1(1; π/17) = (13, 4, 15, 2)π/17 to scale.

The 34 slots of the perpendicular class (short grey ticks at the vertices, a_i at V_i); one prong ending at a right angle on a side (×; from V_2 onto V_0V_1);
one swapped pair, the prong from V_0 to V_2 after two reflections and its reverse (the chord of the run across the apex fan, Rem `rem:onset`);
the first segments of a prong that reaches no vertex (it lies in Theorem C's minimal component).
CONTROLS (asserted): 34 slots (= (k − 2)N); the drawn swapped prongs end at V_2 and V_0 and are each other's reverse (same points,
reversed, 1e-25); the perpendicular prong's last hit is at a right angle; the capped prong reaches no vertex in 400 bounces.
Prongs traced with probes/s910_poly_slots.Poly (exact directions, mpmath positions). Not pre-registered: a figure. PRIOR ART: s1076_fig_ear.py (style);
s910_poly_slots (the tracer). DATA: none.
Output: figs/fig_slots.pdf (+ .png), copied to tex/oddpoly/fig_slots.pdf.
Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1078_fig_slots.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = odd_polygons/)
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                       # noqa: E402
import mpmath as mp                                   # noqa: E402

import poly_slots as PS                          # noqa: E402

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["mathtext.fontset"] = "cm"
plt.rcParams["font.size"] = 8
mp.mp.dps = 40
N = 17


def pi17():
    x = mp.pi / N
    L = [2 * mp.sin(x) * mp.cos(x), 2 * mp.sin(x) * mp.cos(3 * x), mp.sin(4 * x), mp.sin(4 * x)]
    return PS.Poly([N - 4, 4, N - 2, 2], N, lengths=L)


def path(P, i, d, cap):
    """points of the prong from V_i in direction d, and how it ends"""
    pts, Q = [P.V[i]], P.V[i]
    for _ in range(cap):
        h = P.first_hit(Q, d, None)
        pts.append(h[2])
        if h[0] == 'vertex':
            return pts, ('vertex', h[1])
        j = h[1]
        if (d - P.m[j] - N) % (2 * N) == 0:
            return pts, ('perp', j)
        d = (2 * P.m[j] - d) % (4 * N)
        Q = h[2]
    return pts, ('cap', None)


def xy(pts):
    return [float(p[0]) for p in pts], [float(p[1]) for p in pts]


def main():
    P = pi17()
    C = P.classes()[0]
    sl = P.slots(C)
    assert len(sl) == 2 * N
    ends = {s: P.prong(*s, cap=400) for s in sl}
    sw = [s for s, o in ends.items() if o[0] == 'vertex' and o[3] == 2]
    pr = [(2, 51)]                                  # the prong from V_2 straight down onto V_0V_1, at a right angle
    assert ends[pr[0]][0] == 'perp' and ends[pr[0]][1] == 0
    cp = [s for s, o in ends.items() if o[0] == 'cap']
    assert len(sw) == 2 and cp, (sw, cp)
    (pa, ea), (pb, eb) = path(P, *sw[0], 10), path(P, *sw[1], 10)
    assert {ea[1], eb[1]} == {0, 2} and all(abs(p[0] - q[0]) + abs(p[1] - q[1]) < mp.mpf(10) ** -25 for p, q in zip(pa, reversed(pb)))
    fig, ax = plt.subplots(figsize=(6.2, 2.6))
    V = P.V + [P.V[0]]
    ax.fill(*xy(V), color='#f4f4f4', lw=0)
    ax.plot(*xy(V), color='k', lw=0.8)
    span = float(max(abs(v[0]) for v in P.V))
    tick = 0.07 * span
    for (i, d) in sl:
        ux, uy = P.unit(d)
        ax.plot([float(P.V[i][0]), float(P.V[i][0] + tick * ux)], [float(P.V[i][1]), float(P.V[i][1] + tick * uy)], color='0.55', lw=0.5)
    # a prong ending at a right angle
    pp, ep = path(P, *pr[0], 10)
    assert ep[0] == 'perp'
    ax.plot(*xy(pp), color='#2ca02c', lw=1.0)
    ax.plot([float(pp[-1][0])], [float(pp[-1][1])], 'x', color='#2ca02c', ms=5, mew=1.2)
    # the swapped pair
    ax.plot(*xy(pa), color='#d62728', lw=1.3)
    mid = len(pa) // 2
    for k, (a, b) in enumerate(zip(pa, pa[1:])):
        ax.annotate('', xy=(float(a[0] + 0.55 * (b[0] - a[0])), float(a[1] + 0.55 * (b[1] - a[1]))),
                    xytext=(float(a[0] + 0.45 * (b[0] - a[0])), float(a[1] + 0.45 * (b[1] - a[1]))),
                    arrowprops=dict(arrowstyle='->', color='#d62728', lw=0.9, mutation_scale=9))
    # a prong reaching no vertex: its first segments
    pc, ec = path(P, *cp[0], 400)
    assert ec[0] == 'cap'
    pc12, _ = path(P, *cp[0], 9)
    ax.plot(*xy(pc12), color='#1f77b4', lw=0.6, ls='--')
    off = [(-0.06, -0.05), (0.0, -0.06), (0.015, 0.0), (-0.02, 0.03)]
    for i, v in enumerate(P.V):
        ax.annotate(f'$V_{i}$', (float(v[0]) + off[i][0] * span, float(v[1]) + off[i][1] * span), annotation_clip=False)
    ax.set_aspect('equal'); ax.axis('off')
    fig.savefig('figs/fig_slots.pdf', bbox_inches='tight', pad_inches=0.02)
    fig.savefig('figs/fig_slots.png', dpi=160, bbox_inches='tight', pad_inches=0.02)
    print('ok: slots', len(sl), 'swapped', sw, 'perp', pr[0], 'cap', cp)


if __name__ == '__main__':
    main()
