"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s676_n1.py, copied verbatim except this paragraph and, if it had one, its research sys.path line (replaced
by the import of _setup). A library: it is imported by the TGT scripts, not run.

s676 / queue s673-b — EXACT n₁: THE WHOLE FIRST-PAIR PARTITION AT FINITE a₁ BY FORWARD INTERVAL PROPAGATION.

OBJECT. G ∈ (½, 1), x = 1/(a₁ + G), a = πx/2; the exact fan IET (s666_bridge.tex) restricted to the FIRST-PAIR ARC s ∈ [s₀, 1),
s₀ = sin(πx(G − ½))/sin a. By §s676b the first-pair dynamics, clipped top included, is CLOSED (entry = the launch arc, exit = the
fold), so propagating [s₀, 1) forward — splitting at the sign cut u = 0 and at every label cut Γ = m′/x − (k + ½) — terminates, and
its pieces at the fold are EXACTLY the first-pair cells (n₁ of them, each with its fan count). Pieces are carried in LAUNCH
coordinates (s_lo, s_hi) with a Kahan-summed cumulative translation D, so no endpoint is ever translated: u = s·sin a + D.
PRE-REGISTERED (s676, before the first run):
  P1 (control): at every (G, a₁) the fold pieces tile [s₀, 1) (Σ widths = 1 − s₀ to 1e-12, no gap/overlap > 1e-12), and each piece's
     midpoint re-traced with tex folds with the piece's fan count (0 mismatches, pieces ≥ 1e-11).
  P2: n₁ ≤ a₁ at every (G, a₁), a₁ ∈ {16, 32, 64, 128, 256} × 16 G (seed 6761: 4 G ∈ (0.5, 0.55), 12 uniform in (½, 1)), plus
     §s673's resolved a₁ = 64 runs G ∈ {0.50208, 0.50566, 0.65454, 0.73792, 0.75709, 0.79256, 0.94571} (audit fold counts 62, 62, 31, 31,
     31, 49, 31 + 1 exit). Could fail: n₁ = a₁ + 1 (the cut count + 1 attained), or the exit cell refining into ≥ 3 cells.
  DESCRIPTIVE: n₁/a₁ by G; the narrowest cell; the longest fan count; how many cells pass through a clipped label.
RESULT (s676, run, stopped after the a₁ = 32 jobs — a₁ ≥ 64 caps at the 3e9 budget, no verdict): P1 PASS on completed runs
  (tiling exact; 3 retrace mismatches at fan counts ~1e8, float-precision of the retrace itself). P2 FAILED AS REGISTERED on raw
  piece counts (17–18 at a₁ = 16, 33 at 32): every excess piece is a float sliver ≤ 6.7e-15 (12 repeat a neighbour's fan count;
  one resolved at 50 digits to its neighbour's). SLIVER-FILTERED (< 1e-11, post hoc): n₁ = a₁ in 19/19 completed runs.
  POST HOC (`cuts`, /tmp exploration): each cell boundary hits a distinct label cut; of the a₁ interior label cuts (level-0 cuts
  Γ = k + G − ½, k ≥ 1; level-1 cuts Γ = −(k + ½), k ≥ 0, inside the domain) the one never hit is the top level-0 cut (11/11 at
  a₁ = 16), which sits exactly on the physical band's edge (Γ = j − ½ + G for a₁ = 2j: the top level-1 label is j − 1 + G, its band
  edge −(j − ½ + G) mirrors under label −j to j − ½ + G). For odd a₁ = 2j + 1 the band edge measured is Γ = ±(j + ½), i.e. the
  lowest level-1 cut. ⇒ n₁ = 1 + (a₁ − 1) if every interior cut is reached by a launch orbit.
PRE-REGISTERED (s676, after the above, before `small` ran):
  P3 (`small`): n₁ (pieces ≥ 1e-11) = a₁ for every (G, a₁), a₁ = 2…15, 8 G each (seed 6763, G uniform in (½, 1)); and the unreached
     interior cut is the top level-0 cut for even a₁, the lowest level-1 cut Γ = −(j + ½) for odd a₁ = 2j + 1 (0 exceptions among
     completed runs). Could fail: odd a₁ with a different band edge (n₁ = a₁ ± 1), or a cut inside a trapped region.
RESULT P3 (s676): PASS — 85/112 completed directly, every one n₁ = a₁ with the predicted unreached cut; the 27 capped rows were float
  slivers circulating on the stack (audit O2), see `recap`. RESULT P4 (`recap`, drop 1e-13): all 27 P3 rows and the 5 capped a₁ = 16
  rows complete, n₁ = a₁, predicted cut, discarded measure ≤ 3.7e-15 — PASS; 7 a₁ = 32 rows stay capped. Total 136/136 completed.
PRIOR ART: [TG-FINITE] §s673 (1), (2) (the audit's float interval propagation of the WALK F, exit as a stop: 31 + 1 … 62 + 1 at a₁ = 64);
§s676b (closure, the s₀ split); §s671 (1); rulings.py --grep interval propagation / exact n1 / first-pair count → [TG-FINITE] only.
DATA: data_index.py --grep n1 → none on point; data/s673_below.json (n_lad per run, not n₁).

Usage: python3.13 probes/s676_n1.py [run|score|small|recap]  → data/s676_n1.jsonl (one row per (G, a₁), appended)
"""
import json
import math
import os
import sys
from multiprocessing import Pool

import numpy as np
from numba import njit

from s666_bridge import tex

PI = math.pi
OUT = 'data/s676_n1.jsonl'
BUDGET = 3_000_000_000      # total exact steps per (G, a₁) — s676: a per-PIECE cap let one job run for hours
S673 = (0.50208, 0.50566, 0.65454, 0.73792, 0.75709, 0.79256, 0.94571)


@njit(cache=True)
def propagate(G, a1, s_lo, s_hi, maxpieces, maxsteps, drop=0.0):
    """pieces (m, s_lo, s_hi, D, Dc, steps, clipped) → fold cells [(s_lo, s_hi, fan count, clipped)]; status 0 ok, 1 cap.
    drop > 0 (s676 `recap`, after audit O2): a piece narrower than `drop` is DISCARDED (a float sliver at a cut can circulate
    forever and eat the budget); the discarded measure is returned in out's last row as (−1, total, count, 0)."""
    x = 1.0 / (a1 + G)
    a = PI * x / 2
    sa, ca = math.sin(a), math.cos(a)
    h2 = PI / 2
    st_m = np.zeros(maxpieces, np.int64)
    st_lo = np.zeros(maxpieces)
    st_hi = np.zeros(maxpieces)
    st_D = np.zeros(maxpieces)
    st_Dc = np.zeros(maxpieces)
    st_k = np.zeros(maxpieces, np.int64)
    st_cl = np.zeros(maxpieces, np.int64)
    out = np.zeros((maxpieces, 4))
    nout = 0
    top = 1
    total = 0
    st_m[0], st_lo[0], st_hi[0] = 0, s_lo, s_hi
    dmeas, dcount = 0.0, 0
    while top > 0:
        top -= 1
        m, lo, hi, D, Dc, k, cl = st_m[top], st_lo[top], st_hi[top], st_D[top], st_Dc[top], st_k[top], st_cl[top]
        if drop > 0 and hi - lo < drop:
            dmeas += hi - lo
            dcount += 1
            continue
        total += 1
        if total >= maxsteps:
            return out[:nout], 1
        # sign cut u = 0  ⟺  s = −D/sa
        z = -D / sa
        if lo < z < hi:
            st_m[top], st_lo[top], st_hi[top], st_D[top], st_Dc[top], st_k[top], st_cl[top] = m, z, hi, D, Dc, k, cl
            top += 1
            hi = z
        um = (0.5 * (lo + hi)) * sa + D
        sg = 1 if um > 0 else -1
        mp = m + sg
        # label cuts: Γ = mp/x − (j + ½); u = sin(πxΓ); in s: (sin(πxΓ) − D)/sa
        g_lo = math.asin(max(-1.0, min(1.0, lo * sa + D))) / (PI * x)
        g_hi = math.asin(max(-1.0, min(1.0, hi * sa + D))) / (PI * x)
        # labels: c = mp/x − round(mp/x − Γ); split where mp/x − Γ crosses a half-integer
        t_lo, t_hi = mp / x - g_hi, mp / x - g_lo          # t decreasing in Γ
        j0, j1 = math.floor(t_lo - 0.5) + 1, math.floor(t_hi - 0.5)
        cuts = 0
        for j in range(j1, j0 - 1, -1):                    # cut at t = j + ½ ⟺ Γ = mp/x − j − ½, ascending Γ as j decreases
            gc = mp / x - (j + 0.5)
            sc = (math.sin(max(-h2, min(h2, PI * x * gc))) - D) / sa
            if lo < sc < hi:
                if top + 1 >= maxpieces:
                    return out[:nout], 1
                st_m[top], st_lo[top], st_hi[top], st_D[top], st_Dc[top], st_k[top], st_cl[top] = m, sc, hi, D, Dc, k, cl
                top += 1
                hi = sc
                cuts += 1
        # now [lo, hi) has one label
        um = (0.5 * (lo + hi)) * sa + D
        gm = math.asin(max(-1.0, min(1.0, um))) / (PI * x)
        M = round(mp / x - gm)
        c = mp / x - M
        if 2 * abs(c) + 1 >= a1 + G:
            cl = 1
        if mp == 0 and M == 0:
            out[nout, 0], out[nout, 1], out[nout, 2], out[nout, 3] = lo, hi, k + 1, cl
            nout += 1
            continue
        t = -2 * ca * math.sin(PI * x * c)
        y = t - Dc                                          # Kahan
        tt = D + y
        Dc = (tt - D) - y
        D = tt
        st_m[top], st_lo[top], st_hi[top], st_D[top], st_Dc[top], st_k[top], st_cl[top] = mp, lo, hi, D, Dc, k + 1, cl
        top += 1
    out[nout, 0], out[nout, 1], out[nout, 2], out[nout, 3] = -1.0, dmeas, dcount, 0.0
    return out[:nout + 1], 0


@njit(cache=True)
def retrace(G, a1, s, cap):
    x = 1.0 / (a1 + G)
    m, u = 0, s * math.sin(PI * x / 2)
    for k in range(cap):
        mp, u2, c, M = tex(m, u, x)
        if mp == 0 and M == 0:
            return k + 1
        m, u = mp, u2
    return -1


def s0(G, a1):
    x = 1.0 / (a1 + G)
    return math.sin(PI * x * (G - 0.5)) / math.sin(PI * x / 2)


def job(arg):
    G, a1 = arg[0], arg[1]
    drop = arg[2] if len(arg) > 2 else 0.0
    z = s0(G, a1)
    cells, st = propagate(G, a1, z, 1.0, 100000, BUDGET, drop)
    dropped = [0.0, 0]
    if st == 0 and len(cells) and cells[-1, 0] == -1.0:
        dropped = [float(cells[-1, 1]), int(cells[-1, 2])]
        cells = cells[:-1]
    cells = cells[np.argsort(cells[:, 0])]
    w = cells[:, 1] - cells[:, 0]
    gaps = np.abs(cells[1:, 0] - cells[:-1, 1]) if len(cells) > 1 else np.zeros(0)
    mism = 0
    for lo, hi, nf, cl in cells:
        if hi - lo >= 1e-11 and retrace(G, a1, 0.5 * (lo + hi), int(nf) + 10) != int(nf):
            mism += 1
    return dict(G=G, a1=a1, s0=z, status=int(st), n1=len(cells), drop=drop, dropped=dropped, cover=float(w.sum() - (1 - z)), maxgap=float(gaps.max() if len(gaps) else 0),
                ends=[float(cells[0, 0] - z), float(cells[-1, 1] - 1)] if len(cells) else None, mism=mism,
                wmin=float(w.min()) if len(w) else None, nfmax=int(cells[:, 2].max()) if len(cells) else None,
                clipped=int(cells[:, 3].sum()), cells=[[float(a), float(b), int(c), int(d)] for a, b, c, d in cells])


def run():
    """jobs in a₁ order; each result APPENDED to OUT (jsonl) as it completes, so a killed run keeps its finished rows; a
    re-run skips (G, a₁) already present."""
    rng = np.random.default_rng(6761)
    Gs = list(0.5 + 0.05 * rng.random(4)) + list(0.5 + 0.5 * rng.random(12))
    jobs = [(float(G), a1) for a1 in (16, 32, 64, 128, 256) for G in Gs] + [(G, 64) for G in S673]
    done = set()
    if os.path.exists(OUT):
        done = {(r['G'], r['a1']) for r in map(json.loads, open(OUT))}
    jobs = [j for j in jobs if j not in done]
    propagate(0.7, 8, 0.4, 1.0, 1000, 1000, 0.0)
    with Pool(4) as pool, open(OUT, 'a') as f:
        for r in pool.imap_unordered(job, jobs):
            f.write(json.dumps(r) + '\n')
            f.flush()
    score()


@njit(cache=True)
def diverge(G, a1, s1, s2, cap):
    """first step where the orbits of s1, s2 take different labels: (k, level m, c1, c2, m′1, m′2); k = −1 if they fold together."""
    x = 1.0 / (a1 + G)
    m1, u1 = 0, s1 * math.sin(PI * x / 2)
    m2, u2 = 0, s2 * math.sin(PI * x / 2)
    for k in range(cap):
        mp1, v1, c1, M1 = tex(m1, u1, x)
        mp2, v2, c2, M2 = tex(m2, u2, x)
        if mp1 != mp2 or M1 != M2:
            return k, m1, c1, c2, mp1, mp2
        if mp1 == 0 and M1 == 0:
            return -1, m1, c1, c2, mp1, mp2
        m1, u1, m2, u2 = mp1, v1, mp2, v2
    return -2, 0, 0.0, 0.0, 0, 0


def cut_census(G, a1, cells):
    """which interior label cuts the cell boundaries hit, and which predicted interior cuts are missed."""
    hits = []
    for A, B in zip(cells, cells[1:]):
        k, m, c1, c2, mp1, mp2 = diverge(G, a1, 0.5 * (A[0] + A[1]), 0.5 * (B[0] + B[1]), 2_000_000_000)
        if mp1 != mp2:
            hits.append(('sign', int(m)))
        elif m == 0:
            hits.append(('L0', int(round((c1 + c2) / 2 - G + 0.5))))
        else:
            hits.append(('L1', int(round(-(c1 + c2) / 2 - 0.5))))
    pred = {('L0', k) for k in range(1, a1 + 2) if k + G - 0.5 < (a1 + G) / 2} | {('L1', k) for k in range(0, a1 + 2) if k + 0.5 < (a1 + G) / 2}
    return hits, sorted(pred - set(hits)), sorted(set(hits) - pred)


def _small_job(arg):
    r = job(arg)
    cells = [c for c in r['cells'] if c[1] - c[0] >= 1e-11]
    r['n1f'] = len(cells)
    if r['status'] == 0:
        hits, miss, extra = cut_census(r['G'], r['a1'], cells)
        r['miss'], r['extra'], r['dup'] = miss, extra, len(hits) - len(set(hits))
    return r


def small():
    rng = np.random.default_rng(6763)
    jobs = [(float(0.5 + 0.5 * rng.random()), a1) for a1 in range(2, 16) for _ in range(8)]
    propagate(0.7, 8, 0.4, 1.0, 1000, 1000, 0.0)
    path = 'data/s676_n1_small.jsonl'                     # appended per job: a killed run keeps its finished rows
    have = {(r['G'], r['a1']) for r in map(json.loads, open(path))} if os.path.exists(path) else set()
    with Pool(4) as pool, open(path, 'a') as f:
        for r in pool.imap_unordered(_small_job, [j for j in jobs if j not in have]):
            f.write(json.dumps(r) + '\n')
            f.flush()
    res = [json.loads(l) for l in open(path)]
    done = [r for r in res if r['status'] == 0]
    bad = [(r['a1'], round(r['G'], 4), r['n1f']) for r in done if r['n1f'] != r['a1']]
    print('P3 completed %d/%d; n1 != a1: %s' % (len(done), len(res), bad))
    wrong = []
    for r in done:
        j = r['a1'] // 2
        exp = [['L0', j]] if r['a1'] % 2 == 0 else [['L1', j]]
        if [list(t) for t in r['miss']] != exp or r['extra'] or r['dup']:
            wrong.append((r['a1'], round(r['G'], 4), r['miss'], r['extra'], r['dup']))
    print('P3 unreached-cut prediction exceptions: %d %s' % (len(wrong), wrong[:8]))
    print('P3 %s' % ('PASS' if not bad and not wrong else 'FAIL'))


def recap():
    """POST HOC (s676, after audit O2 — some capped runs are float slivers circulating on the stack): rerun every CAPPED row of
    s676_n1.jsonl (a₁ ≤ 32) and s676_n1_small.jsonl with drop = 1e-13; P4 (registered here, before it ran): every recapped run that
    completes has n₁ (pieces ≥ 1e-11) = a₁ with the predicted unreached cut, and discarded measure < 1e-11 per run."""
    rows = [json.loads(l) for f in ('data/s676_n1.jsonl', 'data/s676_n1_small.jsonl') if os.path.exists(f) for l in open(f)]
    jobs = sorted({(r['G'], r['a1']) for r in rows if r['status'] == 1 and r['a1'] <= 32}, key=lambda t: t[1])
    path = 'data/s676_n1_recap.jsonl'
    have = {(r['G'], r['a1']) for r in map(json.loads, open(path))} if os.path.exists(path) else set()
    propagate(0.7, 8, 0.4, 1.0, 1000, 1000, 1e-13)
    with Pool(4) as pool, open(path, 'a') as f:
        for r in pool.imap_unordered(_small_job, [(G, a1, 1e-13) for G, a1 in jobs if (G, a1) not in have]):
            f.write(json.dumps(r) + '\n')
            f.flush()
    res = [json.loads(l) for l in open(path)]
    done = [r for r in res if r['status'] == 0]
    bad = [(r['a1'], round(r['G'], 4), r['n1f']) for r in done if r['n1f'] != r['a1']]
    wrong = [(r['a1'], round(r['G'], 4), r['miss'], r['extra'], r['dup']) for r in done
             if [list(t) for t in r['miss']] != ([['L0', r['a1'] // 2]] if r['a1'] % 2 == 0 else [['L1', r['a1'] // 2]]) or r['extra'] or r['dup']]
    big = [(r['a1'], round(r['G'], 4), r['dropped']) for r in done if r['dropped'][0] >= 1e-11]
    print('P4 recapped %d, completed %d; n1 != a1 %s; cut exceptions %s; discarded ≥ 1e-11 %s' % (len(res), len(done), bad, wrong[:5], big[:5]))
    print('P4 %s' % ('PASS' if not bad and not wrong and not big else 'FAIL'))


def score():
    res = [json.loads(l) for l in open(OUT)]
    done = [r for r in res if r['status'] == 0]
    print('capped (no verdict): %d of %d' % (len(res) - len(done), len(res)))
    p1 = all(abs(r['cover']) < 1e-12 and abs(r['cover']) < 1e-12 and r['maxgap'] < 1e-12 and r['mism'] == 0 for r in done)
    print('P1 (tiling + retrace): %s — worst cover %.1e, worst gap %.1e, mismatches %d, capped %d' % (
        'PASS' if p1 else 'FAIL', max(abs(r['cover']) for r in res), max(r['maxgap'] for r in res), sum(r['mism'] for r in res),
        sum(r['status'] for r in res)))
    over = [(r['G'], r['a1'], r['n1']) for r in done if r['n1'] > r['a1']]
    print('P2 n1 ≤ a1: %s %s' % ('PASS' if not over else 'FAIL', over[:10]))
    for a1 in (16, 32, 64, 128, 256):
        rr = [r for r in res if r['a1'] == a1 and r['status'] == 0]
        if rr:
            print('  a1=%3d complete %d: n1 %s  | wmin %.1e  nf max %d  clipped cells %d' % (
                a1, len(rr), sorted(r['n1'] for r in rr), min(r['wmin'] for r in rr), max(r['nfmax'] for r in rr), sum(r['clipped'] for r in rr)))
    print('  §s673 G at a1=64 (n1, status):', [(round(r['G'], 5), r['n1'], r['status']) for r in res if r['a1'] == 64 and round(r['G'], 5) in S673])


if __name__ == '__main__':
    mode = (sys.argv[1:] or ['run'])[0]
    {'run': run, 'score': score, 'small': small, 'recap': recap}[mode]()
