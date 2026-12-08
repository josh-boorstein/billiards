"""[Deposit] the figure fig_transfer.pdf. Paper: "Non-periodic perpendicular billiards in rational polygons of every odd denominator N >= 15". Research name: probes/s1078_fig_transfer.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under odd_polygons/) and this paragraph. Run through run_all.py; the usage lines below are the research repo's. Bracketed IDs and section marks (§sNNN) refer to the project's internal ledgers.

s1078 (paper O referee B, B9(iii)): the transfer graphs of the trapezoids (2,3,6,7)π/9 (ℓ = 3) and (1,3,6,8)π/9 (ℓ = 1), drawn by layers.

Node (Y, d): cap Y ∈ {L, R}, direction d ∈ C entering it (d in units π/2N, odd). Edges as in §`sec:7.2`, computed exactly by the s932 census
code (s931_twist_walls.Geo.cap_map). Layer of a node = the longest path ending at it; isolated nodes listed apart. The two trapezoids share the
right cap (a_1 = 3), so the edges out of R agree; the π/9 left cap of (1,3,6,8)/9 absorbs every ray (Lemma `lem:C`), so L has no out-edges.
CONTROLS (asserted): both graphs acyclic; longest paths 3 and 1 (= s932's chain, data/s932_transfer_census.json); the R-edges agree.
Not pre-registered: a figure. PRIOR ART: probes/s932_transfer_census.py (the graph definition, copied). DATA: data/s932_transfer_census.json (chains).
Output: figs/fig_transfer.pdf (+ .png), copied to tex/oddpoly/fig_transfer.pdf.
Run: PYTHONPATH=.:engine:probes:archive/scripts_2026-07:archive/scripts_2026-08 .venv/bin/python3.13 probes/s1078_fig_transfer.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = odd_polygons/)
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                       # noqa: E402

import row08_walls as TW                         # noqa: E402

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["mathtext.fontset"] = "cm"
plt.rcParams["font.size"] = 8


def graph(a):
    N = a[0] + a[3]
    TW.N = N
    G, nodes = TW.Geo(a), {}
    for d in range(1, 4 * N, 2):
        cs = G.sg(G.cos(d))
        if cs == 0:
            continue
        X, outs = ('R' if cs > 0 else 'L'), set()
        for p in G.cap_map(X, d):
            if p['kind'] == 'exit':
                Y = 'L' if X == 'R' else 'R'
                outs |= {(Y, p['d']), (Y, (-p['d']) % (4 * N))}
        nodes[(X, d)] = outs
    return nodes


def layers(g):
    lay = {}

    def f(v, stack=()):
        assert v not in stack, 'cycle'
        if v not in lay:
            preds = [u for u in g if v in g[u]]
            lay[v] = 1 + max((f(u, stack + (v,)) for u in preds), default=-1)
        return lay[v]
    for v in g:
        f(v)
    return lay


def draw(ax, a, title):
    g = graph(a)
    lay = layers(g)
    indeg = {v: 0 for v in g}
    for u in g:
        for w in g[u]:
            indeg[w] += 1
    iso = sorted(v for v in g if not g[v] and indeg[v] == 0)
    live = [v for v in g if v not in iso]
    ell = max(lay[v] for v in live)
    pos = {}
    for k in range(ell + 1):
        col = sorted((v for v in live if lay[v] == k), key=lambda v: (v[0], v[1]))
        for i, v in enumerate(col):
            pos[v] = (k, -(i - (len(col) - 1) / 2))
    for u in live:
        for w in g[u]:
            (x0, y0), (x1, y1) = pos[u], pos[w]
            ax.annotate('', xy=(x1 - 0.17, y1), xytext=(x0 + 0.17, y0),
                        arrowprops=dict(arrowstyle='->', lw=0.5, color='#1f77b4' if u[0] == 'L' else '#d62728', mutation_scale=6))
    for v, (x, y) in pos.items():
        ax.text(x, y, f'${v[0]}\\,{v[1]}$', ha='center', va='center', fontsize=7,
                bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='0.6', lw=0.4))
    ys = [p[1] for p in pos.values()]
    ax.text(ell / 2, min(ys) - 1.1, 'isolated: ' + ', '.join(f'${v[0]}\\,{v[1]}$' for v in iso) if iso else 'no isolated nodes',
            ha='center', fontsize=7, color='0.35')
    ax.set_title(title, fontsize=8)
    ax.set_xlim(-0.5, max(ell, 1) + 0.5); ax.set_ylim(min(ys) - 1.5, max(ys) + 0.6)
    ax.axis('off')
    return g, ell


def main():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.2, 3.0), gridspec_kw=dict(width_ratios=[1.6, 1]))
    g1, l1 = draw(a1, (2, 3, 6, 7), r'(a) $(2, 3, 6, 7)\pi/9$: $\ell = 3$')
    g2, l2 = draw(a2, (1, 3, 6, 8), r'(b) $(1, 3, 6, 8)\pi/9$: $\ell = 1$')
    assert (l1, l2) == (3, 1)
    assert all(g1[v] == g2[v] for v in g1 if v[0] == 'R') and all(not g2[v] for v in g2 if v[0] == 'L')
    fig.savefig('figs/fig_transfer.pdf', bbox_inches='tight', pad_inches=0.02)
    fig.savefig('figs/fig_transfer.png', dpi=160, bbox_inches='tight', pad_inches=0.02)
    print('ok: ell', l1, l2)


if __name__ == '__main__':
    main()
