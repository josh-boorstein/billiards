"""[Deposit] CNT, Figure fig:partitions (the two partitions of L at pair 0 and the m cells, (m, e) = (4, 1.1)). Run by run_count.py.
Paper: CNT = "Perpendicular beams in right triangles: for all but countably many acute angles between pi/(2m + 2) and pi/(2m + 1),
exactly m beams stay in the first pair of levels" (in preparation).
Research name: probes/s1171_fig_partitions.py, copied verbatim except the import of _setup, the output paths (figs/ under
beam_panels/; no copy into the paper's source tree) and this paragraph.

s1171 figure keeper: tgcount Figure `fig:partitions` -- the two partitions of L = (u_m, u_j) at pair 0 and the m cells.

At (m, e) = (4, 1.1) (scanned m = 4, 5 x 8 values of e: the most even cells; smallest 2.2 % of L): stage O row = the windows O_h = (u_{m-h}, u_{m-h-1}) (labels e + 2h), stage E row = the return window part
(u_m, u_0) and E_h = (u_{h-1}, u_h) (labels 2h); interior cuts dashed; the cells on I = (u_m, u_0) x {O} coloured, and I again magnified below. Cell boundaries
are the points where the backward F-orbits of the interior cuts enter I (Proposition `prop:cutcount` (2)), computed with
probes/s1171_countexc.py's System (40 digits). Checks: m - 1 boundaries found, m cells.
Output: tex/tgcount/fig_partitions.pdf (TrueType fonts).
Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1171_fig_partitions.py
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import mpmath as mp

from s1171_countexc import System

matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42

M_, E_ = 4, mp.mpf('1.1')


def boundaries(S, cap=100000):
    out = []
    for z, st in [(z, 'O') for z in S.ocuts] + [(z, 'E') for z in S.ecuts]:
        q, s = z, st
        for _ in range(cap):
            r = S.Finv(q, s)
            if r is None:
                break
            q, s = r
            if S.in_I(q, s):
                out.append((float(q), float(z), st))
                break
    return sorted(out)


def main():
    S = System(M_, mp.pi / (2 * M_ + E_))
    u = {n: float(v) for n, v in S.u.items()}
    m, j, jb = S.m, S.j, S.Hc
    bd = boundaries(S)
    assert len(bd) == m - 1, bd
    fig, ax = plt.subplots(figsize=(10, 3.6))
    yO, yE, hh = 1.0, 0.0, 0.32
    lo, hi = u[m], u[j]
    # stage O windows
    for h in range(jb + 1):
        a, b = u[m - h], u[m - h - 1]
        ax.add_patch(plt.Rectangle((a, yO - hh / 2), b - a, hh, fill=False, lw=1.2))
        lab = r'$O_{%d}$' % h + '\n' + (r'$e$' if h == 0 else r'$e+%d$' % (2 * h))
        ax.text((a + b) / 2, yO + hh / 2 + 0.06, lab, ha='center', va='bottom', fontsize=9)
    # cells on I at stage O
    cols = ['#4C72B0', '#DD8452', '#55A868', '#C44E52', '#8172B3', '#937860']
    pts = [u[m]] + [q for q, _, _ in bd] + [u[0]]
    for i in range(len(pts) - 1):
        ax.add_patch(plt.Rectangle((pts[i], yO - hh / 2), pts[i + 1] - pts[i], hh, color=cols[i % len(cols)], alpha=0.75, lw=0))
    ax.text((u[m] + u[0]) / 2, yO + hh / 2 + 0.06, r'$I$', ha='center', va='bottom', fontsize=9)
    # stage E windows
    ax.add_patch(plt.Rectangle((u[m], yE - hh / 2), u[0] - u[m], hh, fill=True, color='0.85', lw=0))
    ax.add_patch(plt.Rectangle((u[m], yE - hh / 2), u[0] - u[m], hh, fill=False, lw=1.2))
    ax.text((u[m] + u[0]) / 2, yE - hh / 2 - 0.08, 'return', ha='center', va='top', fontsize=9)
    for h in range(1, j + 1):
        a, b = u[h - 1], u[h]
        ax.add_patch(plt.Rectangle((a, yE - hh / 2), b - a, hh, fill=False, lw=1.2))
        ax.text((a + b) / 2, yE - hh / 2 - 0.08, r'$E_{%d}$' % h + '\n' + r'$%d$' % (2 * h), ha='center', va='top', fontsize=9)
    # interior cuts
    for n in list(range(0, j)) + list(range(j + 1, m)):
        ax.plot([u[n], u[n]], [yE - hh / 2 - 0.02, yO + hh / 2 + 0.02], ls=':', color='0.4', lw=0.9)
    for n in range(0, m + 1):
        ax.text(u[n], -0.62, r'$u_{%d}$' % n, ha='center', va='top', fontsize=9)
    # I magnified to the full width
    yI, sc = -1.25, (hi - lo) / (u[0] - u[m])
    X = lambda x: lo + (x - u[m]) * sc
    for i in range(len(pts) - 1):
        ax.add_patch(plt.Rectangle((X(pts[i]), yI - hh / 2), X(pts[i + 1]) - X(pts[i]), hh, color=cols[i % len(cols)], alpha=0.75, lw=0))
        ax.text((X(pts[i]) + X(pts[i + 1])) / 2, yI, r'$C_{%d}$' % (i + 1), ha='center', va='center', fontsize=9)
    ax.add_patch(plt.Rectangle((lo, yI - hh / 2), hi - lo, hh, fill=False, lw=1.0))
    ax.plot([u[m], lo], [yO - hh / 2 - 0.3, yI + hh / 2], ls='--', color='0.6', lw=0.7)
    ax.plot([u[0], hi], [yO - hh / 2 - 0.3, yI + hh / 2], ls='--', color='0.6', lw=0.7)
    ax.text(lo - 0.04, yI, r'$I$, magnified', ha='right', va='center', fontsize=10)
    ax.text(lo - 0.04, yO, 'stage $O$', ha='right', va='center', fontsize=10)
    ax.text(lo - 0.04, yE, 'stage $E$', ha='right', va='center', fontsize=10)
    ax.set_xlim(lo - 0.42, hi + 0.03)
    ax.set_ylim(-1.5, 1.55)
    ax.axis('off')
    fig.savefig('figs/fig_partitions.pdf', bbox_inches='tight')
    fig.savefig('figs/fig_partitions.png', bbox_inches='tight', dpi=110)
    print('boundaries (point in I, cut, stage):', [(round(q, 5), round(z, 5), st) for q, z, st in bd])


if __name__ == '__main__':
    main()
