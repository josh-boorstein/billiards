"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s1125_rung_coverage.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s1125 — queue `s1125-c`: what the K = −1 rung levels GENERATE at finite a₁ — the share of the (¼, ½) leg described in closed form by
[FOLD-FINITE] ⊕ [RUNG-LEVELS], against T_G's and against the whole finite partition.

PRE-REGISTERED (s1125, before any run).
  Sample. 160 G uniform in (¼, ½) (seed 11254; irrational in floats) — dense, unlike s1048's 4; a₁ = m ∈ {8, 12, 16, 24, 48, 96}.
  Generated cells at (G, m): the rung chain of `s1125_rung_levels` (levels while c_{2k} ≡ 0 mod 4, ≤ 8 levels), each rung kept iff its
  T_G word is admissible at m, its formula lower end is > 0, AND its exact fan_cons cell equals the formula to 1e−9 (so a generated
  cell is a verified exact cell, not a prediction); the chain stops at the first failure. GEN := 1 − (last kept lower end) = the
  measure of [s_last, 1) covered; T_G's analogue TG := 1 − ε₁ε₂⋯ over the same levels (c_even ≡ 0 mod 4 run).
  Whole finite partition: `s676_n1.propagate(G, m, 0, 1, …, drop = 10⁻⁵)` → cells ≥ 10⁻⁵ (count N_fin) for the count share n_gen/N_fin.
  Reported: per m, median and quartiles of GEN, of GEN/TG, of the count share; the fraction of G with GEN ≥ TG − 0.05.
  Prediction (stated to be scored): GEN/TG → 1 as m grows (median ≥ 0.9 at m = 24, ≥ 0.97 at m = 96); count share SMALL (rungs are the
  large cells: median ≤ 25 % at m = 24) — i.e. the closed forms describe most of the MEASURE and few of the CELLS.
  Could it come out otherwise? Yes: the deep levels need admissible words (labels grow with the level) and positive ends, so GEN may
  stall at level 0–1 at accessible m (GEN/TG well below 1), or the count share may be large if few small cells exist.
  Control: at (G, m) the generated cells must be disjoint, adjacent and inside (0, 1] (tiling check), and each must appear among
  propagate's cells (same endpoints to 1e−8) — a generated cell missing from the partition is an instrument error.
PRIOR ART: [CPRIME-063] ↓s1125 (word-region census: T_G-word measure share 96–99 %, cell share 51 % at a₁ = 24, 4 G in (¼, ½));
  [FOLD-FINITE], [RUNG-LEVELS] (§s1125); [TG-COUNT-NT] (T_G's count c₁ + c₃ + … + 2 at irrational G). rulings.py --grep "coverage" /
  "generated" → nothing on the rung chain. DATA: data_index --grep rung → none; the census `data/s1125_word_region_census.json` (4 G).
OUTCOME (s1125, run 1; 160 G × 6 panels, 2 min). Control: 0/960 tiling/presence failures. GEN median 0.788 / 0.811 / 0.833 / 0.853 /
  0.859 / 0.858 at m = 8 / 12 / 16 / 24 / 48 / 96 (q25 0.65 → 0.71, q75 0.89 → 0.95); GEN/TG median 1.023 / 1.012 / 1.008 / 1.004 /
  1.001 / 1.000 (q25 0.883 at m = 8, ≥ 0.994 from m = 16; > 1 because finite rung boundaries sit LOWER, (3)); GEN ≥ TG − 0.05 on
  71 / 72 / 82 / 88 / 95 / 98 % of G; count share n_gen/N_fin median 0.078 / 0.082 / 0.075 / 0.091 / 0.067 / 0.061 (q75 ≤ 0.24); median
  levels 1 (generated) / 1 (T_G) — c₂ ≡ 0 (mod 4) is the minority, so the residue (median ~15 % of the leg) is the base piece below the
  first c_even ≢ 0 (mod 4). Predictions: GEN/TG ≥ 0.9 at m = 24 — MET (1.004); ≥ 0.97 at m = 96 — MET (1.000); count share ≤ 25 % at
  m = 24 — MET (9 %). → general_triangles.md §s1125 (9).
Usage: probes/s1125_rung_coverage.py → data/s1125_rung_coverage.json
"""
import json, math, random
import numpy as np
import mpmath as mp

from s1125_rung_levels import cf_val, tg_word, to_word, B_mp, P_closed
from s676_n1 import propagate

mp.mp.dps = 50
OUT = 'data/s1125_rung_coverage.json'
MS = (8, 12, 16, 24, 48, 96)


def cf_digits(x, n=40):
    d = []
    for _ in range(n):
        if x < 1e-12: break
        a = int(1 / x); d.append(a); x = 1 / x - a
    return d


def chain(G, m, maxlev=8):
    sig = 4 * (0.5 - G); digs = cf_digits(sig); e = 2 * G
    # T_G levels: run while c_{2k} ≡ 0 mod 4
    levels = []; scale = 1.0; k = 0
    while 2 * k < len(digs) - 2 and k < maxlev:
        ck = digs[2 * k]; tk = cf_val(digs[2 * k:]); levels.append((k, ck, tk, scale))
        scale *= 1 - ck * tk
        if digs[2 * k + 1] % 4: break
        k += 1
    TG = 1 - scale
    A = mp.pi / (2 * m + mp.mpf(e)); a = float(A); z = mp.e ** (2j * A); w = mp.e ** (1j * mp.mpf(e) * A); cot = mp.cot(A)
    M = mp.eye(2); hi = mp.mpf(1); cells = []
    for (k, ck, tk, sc) in levels:
        if k > 0:
            M = M * B_mp(z) ** digs[2 * (k - 1)] * mp.matrix([[1, 0], [0, z ** (digs[2 * k - 1] // 4)]])
        for j in range(ck):
            Y = M * P_closed(j, z); lo = -2 * cot * mp.im(Y[0] + w * Y[1]) - hi
            ks = tg_word(sc * (1 - (j + 0.5) * tk), e)
            if ks is None or lo <= 0:
                return cells, TG, levels
            W = to_word(ks)
            if not (np.cos((W.k1 * e + W.k2) * a) > 0).all():
                return cells, TG, levels
            elo, ehi = W.interval(e, m)
            if abs(elo - float(lo)) > 1e-9 or abs(ehi - float(hi)) > 1e-9:
                return cells, TG, levels
            cells.append((k, j, float(lo), float(hi))); hi = lo
    return cells, TG, levels


def main():
    rng = random.Random(11254)
    Gs = sorted(rng.uniform(0.25, 0.5) for _ in range(160))
    rows = []
    for G in Gs:
        for m in MS:
            cells, TG, levels = chain(G, m)
            GEN = 1 - cells[-1][2] if cells else 0.0
            c, st = propagate(G, m, 0.0, 1.0, 2_000_000, 500_000_000, 1e-5)
            fin = [(float(r[0]), float(r[1])) for r in c if r[0] >= 0 and r[1] - r[0] >= 1e-5]
            # control: generated cells adjacent, inside (0,1], present among propagate's cells
            adj = all(abs(cells[i][2] - cells[i + 1][3]) < 1e-12 for i in range(len(cells) - 1)) and (not cells or abs(cells[0][3] - 1) < 1e-12)
            present = sum(1 for (_, _, lo, hi) in cells if any(abs(lo - a) < 1e-8 and abs(hi - b) < 1e-8 for a, b in fin) or hi - lo < 1e-5)
            rows.append(dict(G=G, m=m, n_gen=len(cells), GEN=GEN, TG=TG, nlev_TG=len(levels), lev_gen=(cells[-1][0] + 1 if cells else 0),
                             N_fin=len(fin), status=int(st), adj=adj, present=present))
    json.dump(rows, open(OUT, 'w'), indent=0)
    bad = [r for r in rows if not r['adj'] or r['present'] != r['n_gen']]
    print('control: tiling/presence failures %d of %d (G, m)' % (len(bad), len(rows)))
    for r in bad[:5]: print('   ', r)
    for m in MS:
        R = [r for r in rows if r['m'] == m]
        gen = np.array([r['GEN'] for r in R]); ratio = np.array([r['GEN'] / r['TG'] for r in R])
        cs = np.array([r['n_gen'] / max(1, r['N_fin']) for r in R]); close = np.mean([r['GEN'] >= r['TG'] - 0.05 for r in R])
        lev = np.array([r['lev_gen'] for r in R]); levT = np.array([r['nlev_TG'] for r in R])
        print('m=%3d  GEN q25/med/q75 %.3f/%.3f/%.3f | GEN/TG %.3f/%.3f/%.3f | GEN>=TG-0.05 %.0f%% | count share %.3f/%.3f/%.3f | levels gen/TG med %d/%d' % (
            m, *np.percentile(gen, [25, 50, 75]), *np.percentile(ratio, [25, 50, 75]), 100 * close, *np.percentile(cs, [25, 50, 75]),
            int(np.median(lev)), int(np.median(levT))))


if __name__ == '__main__':
    main()
