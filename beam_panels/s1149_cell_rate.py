"""[Deposit] TGT, Remark 9.6 (300 random T_G cells, up to 391 steps: median constant 5.5, largest 978). Run by run_tgt.py. Paper: TGT
= "Perpendicular beams in right triangles: above G = 1/4, every staying cell of the limit map has a closed-form region in each
panel, non-empty exactly from a threshold panel on" (in preparation).
Research name: probes/s1149_cell_rate.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any) and this paragraph.

s1149 — queue `s1149-b`: [CELL-RATE] — every T_G cell's panel-m realization set converges to it at O(m⁻²) (a corollary of beamcorr
lem:reduction ⊕ prop:K, general_triangles.md §s1149). This keeper is the CHECK on arbitrary cells (tree, partner, climbers, G < ½).

POST HOC (keeper of scratch data/scratch/s1149/rate_any.py; the tree-word side is probes/s1149_mesh.py).
PRIOR ART: rulings.py --grep reduction → other objects; ledger grep lem:reduction → §s1048 [LIFT-CONV] (limits, no rate), §s1143
  [LIFT-TG-CELLS] (iii) (class points, limits; "m²-constants MEASURED"), §s1048 *candidate uses* (i) (monotonicity, s1049-a) — the
  single-cell rate is not stated; beamcorr cor:conv's "no rate" is about uniformity over all shape lists.
DATA: none stored (per-cell rate is not a store field).
OBJECTS. Random (G, s), G ∈ (0.02, 0.98): the T_G word to its fold (s666_bridge.limit_word); its panel-m realization set = [TG-BRIDGE]'s
  exact interval (s666_bridge.exact_interval, exact for admissible words) at a₁ = m; the T_G cell = the same closed form at a₁ = 10⁷.
  dev(m) = max |panel end − T_G end|; report dev·m² at m = 64…1024 and the ratio 1024 vs 512 (O(m⁻²) ⟺ ratio → 1; a first-order law
  would give 2).
RESULT (s1149): 300 cells (n = 3–391 steps; 88 at G < ½; 151 reach |μ| > 1): ratio 1024/512 ∈ [1.000, 1.004]; constants median 5.5,
  max 978, growing with length; pre-asymptotic at m = 64–128 (ratio 0.63–1.86).
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import sys, os
import _setup  # noqa: F401,E402  (deposit: replaces the research sys.path line)
import resource; resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3,) * 2)
import random, math
from s666_bridge import limit_word, exact_interval
rng = random.Random(11492); rows = []
while len(rows) < 300:
    G = rng.uniform(0.02, 0.98); s = rng.uniform(0.001, 0.999)
    n, ok, sg, ci, mp, gam = limit_word(G, s, 10 ** 9, 400)
    if not ok or n < 2: continue
    lT, hT, _, _ = exact_interval(G, 10 ** 7, n, sg, ci, mp)
    if hT - lT < 1e-6: continue
    M = max(abs(gam[k]) for k in range(n + 1)); cl = any(mp[k] not in (0, 1, -1) for k in range(n + 1))
    d = {}
    for m in (64, 128, 256, 512, 1024):
        if not all(2 * abs(ci[k] + mp[k] * G) + 1 < m + G for k in range(n + 1)): break
        l, h, _, _ = exact_interval(G, m, n, sg, ci, mp); d[m] = max(abs(l - lT), abs(h - hT)) * m * m
    if len(d) == 5: rows.append((G, s, n, M, cl, d))
ratios = [r[5][1024] / r[5][512] for r in rows if r[5][512] > 1e-12]
print(f"{len(rows)} random T_G cells (n = {min(r[2] for r in rows)}..{max(r[2] for r in rows)} steps; G<1/2: {sum(r[0] < .5 for r in rows)}; level |μ|>1 somewhere: {sum(r[4] for r in rows)})")
print(f"dev·m² ratio m=1024 vs 512: min {min(ratios):.3f} median {sorted(ratios)[len(ratios)//2]:.3f} max {max(ratios):.3f}")
print(f"dev·m² ratio m=128 vs 64: " + (lambda q: f"min {min(q):.3f} median {sorted(q)[len(q)//2]:.3f} max {max(q):.3f}")([r[5][128] / r[5][64] for r in rows if r[5][64] > 1e-12]))
print("dev·m² at 1024: median %.2f, max %.1f; vs n: " % (sorted(r[5][1024] for r in rows)[len(rows)//2], max(r[5][1024] for r in rows)) +
      " ".join(f"n≤{b}: {max([r[5][1024] for r in rows if r[2] <= b] or [0]):.1f}" for b in (5, 10, 20, 50, 400)))
# control: a first-order law would give dev·m ratio flat — dev·m² ratio 2
