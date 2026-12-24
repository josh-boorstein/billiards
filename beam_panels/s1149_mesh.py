"""[Deposit] TGT, Remark 9.6 (13 tree words: m^2 times the largest end distance between 4.2 and 67.4, < 1% change from m = 200 to
400; the bridge first certifies between m = 16 and 281). Run by run_tgt.py. Paper: TGT = "Perpendicular beams in right triangles:
above G = 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold
panel on" (in preparation).
Research name: probes/s1149_mesh.py, copied verbatim except the import of _setup (also in place of its research sys.path line, if
any) and this paragraph.

s1149 — queue `s1148-b`: the MESH CHECK for Theorem B (B4). Does [TG-BRIDGE]'s corollary (an admissible T_G cell wider than
2η_w persists at the SAME G, ends within η_w) start where (B1)'s threshold m = 2H + 2 leaves off? And how do (B1)'s EXACT finite
regions ([TREE-CELL]) approach the T_G cell?

POST HOC (keeper of scratch data/scratch/s1149/mesh.py, mesh2.py, run first in-session; not pre-registered).
PRIOR ART: rulings.py --grep tg-bridge → [CPRIME-017/020/022/034/041/063], [LIT-035/036/038]: none compares [TG-BRIDGE]'s
  certified range with the exact finite region; [CPRIME-063] ↓s1124/↓s1125 = the drift in G (word regions, not same-G cells);
  --grep mesh, eta_w → none. Lattice-angle remark: Kenyon–Smillie 2000 Thm 2 (right triangle lattice ⟺ smallest angle π/n) ⊕
  Veech 1989 (literature_review.md Round 7) — the remark is their corollary.
DATA: data_index.py not consulted for a stored certified range (none is a store field); T_G cells recomputed.
OBJECTS. Tree word W, height H; e ∈ (1, 2), G = e/2, panel m, α = π/(2m + e). Exact finite cell: [TREE-CELL] (s1132_tree_cell.cell),
  s ∈ (B_0 − hi, B_0 − lo). T_G cell: the same closed form at m = MINF = 10⁵ (error O(m⁻²) ≈ 10⁻¹⁰). T_G labels c_k, Γ_k:
  s666_bridge.limit_word at the T_G cell's midpoint. [TG-BRIDGE] certifies (W, m, G) iff admissible (2|c_k| + 1 < m + G),
  2(M + 1) < m + G, and width_TG > 2η_w, η_w = 2(πx)²β_w/cos(πx(M + 1)), x = 1/(m + G), β_w = 1/120 + ¼Σ|c_k|.
MEASURED per word: m_same (first m with an exact finite cell at some G of the T_G window, grid 1/4000), m_all (… at every interior
  grid G), m_bridge (first m with a certified G; bisection in m per G — certification is monotone in m), the median of the
  per-G bridge threshold, the max |finite ends − T_G ends| over the grid at m ∈ {25, 50, 100, 200, 400} and its m² scaling, and
  the bound check |ends − T_G| ≤ η_w wherever certified.
Could come out otherwise: m_bridge ≈ 2H + 2 (the mesh holds); a certified G with no finite cell or ends beyond η_w ([TG-BRIDGE]
  wrong or mis-read); dev·m² not flat (a rate other than m⁻²).
RESULT (s1149): → data/s1149_mesh.json; rulings.md [NCYL-793]; outline audits/s1147_transfer_outline.md §9.1b (B4).
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import resource; resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3,) * 2)
import sys, os, math, json
import _setup  # noqa: F401,E402  (deposit: replaces the research sys.path line)
from s1132_tree_cell import cell
from s666_bridge import limit_word
MINF = 100000
WORDS = ['R', 'T', 'RS', 'SR', 'RR', 'RT', 'TT', 'RSRS', 'RTR', 'SSRSSR', 'RRR', 'TTT', 'RTRT']
MR = (25, 50, 100, 200, 400)


def scell(W, e, m):
    al = math.pi / (2 * m + e); B0 = math.sin((e + 1) * al) / math.sin(al)
    lo, hi, *_ = cell(W, e, m); return (B0 - hi, B0 - lo) if hi > lo else None


def run():
    out = {}
    for W in WORDS:
        H = sum(ch in 'RT' for ch in W); grid = []
        for k in range(4000):
            e = 1 + (k + 0.5) / 4000; c = scell(W, e, MINF)
            if c is None: continue
            G = e / 2; n, ok, sg, ci, mp, gam = limit_word(G, 0.5 * (c[0] + c[1]), 10 ** 9, 20000)
            if not ok: continue
            labs = [ci[j] + mp[j] * G for j in range(n + 1)]; M = max(abs(gam[j]) for j in range(n + 1))
            bw = 1 / 120 + 0.25 * sum(abs(l) for l in labs)
            def eta(m, G=G, labs=labs, M=M, bw=bw):
                x = 1 / (m + G)
                if not (all(2 * abs(l) + 1 < m + G for l in labs) and 2 * (M + 1) < m + G): return None
                return 2 * (math.pi * x) ** 2 * bw / math.cos(math.pi * x * (M + 1))
            cert = lambda m: eta(m) is not None and (c[1] - c[0]) > 2 * eta(m)
            lo, hi = 2 * H + 2, 20000
            if not cert(hi): continue
            while lo < hi:
                mid = (lo + hi) // 2; (lo, hi) = (lo, mid) if cert(mid) else (mid + 1, hi)
            grid.append(dict(e=e, c=c, mb=lo, eta=eta, w=c[1] - c[0]))
        mb = min(g['mb'] for g in grid); med = sorted(g['mb'] for g in grid)[len(grid) // 2]
        msame = next(m for m in range(2 * H + 2, 5000) if any(scell(W, g['e'], m) for g in grid))
        mall = next(m for m in range(2 * H + 2, 5000) if all(scell(W, g['e'], m) for g in grid[1:-1]))
        rate, viol, ncert = {}, 0, 0
        for m in MR + (mb, 2 * mb):
            devs = []
            for g in grid:
                f = scell(W, g['e'], m)
                if f is None: continue
                d = max(abs(f[0] - g['c'][0]), abs(f[1] - g['c'][1])); devs.append(d)
                if m >= g['mb']:
                    ncert += 1; viol += d > g['eta'](m) + 1e-12
            if m in MR: rate[m] = dict(maxdev=max(devs), m2=max(devs) * m * m, n=len(devs))
        out[W] = dict(H=H, thr=2 * H + 2, N=len(grid), eT=(grid[0]['e'], grid[-1]['e']), maxw=max(g['w'] for g in grid),
                      m_same=msame, m_all=mall, m_bridge=mb, m_bridge_median=med, rate=rate, bound_checked=ncert, bound_viol=viol)
        r = out[W]
        print(f"{W:7} H={H} thr {r['thr']:2} | same-G {msame:3} all-G {mall:3} | bridge first {mb:4} median {med:4} | "
              f"dev·m² " + " ".join(f"{rate[m]['m2']:.2f}" for m in MR) + f" | η_w bound {ncert - viol}/{ncert}", flush=True)
    json.dump(out, open('data/s1149_mesh.json', 'w'), indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))


if __name__ == '__main__':
    run()
