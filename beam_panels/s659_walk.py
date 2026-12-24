"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s659_walk.py, copied verbatim except this paragraph and, if it had one, its research sys.path line (replaced
by the import of _setup). A library: it is imported by the TGT scripts, not run.

s659 — the winding walk of one branch at irrational x, recorded fan by fan (queue `s656-a`, §185 (12)).

`record(s, x, maxfan)` re-runs `engine/fan_sweep.trace` keeping, per fan k: the winding M_k, the fan
angle g_k, the offset ρ_k, the fan centre c_k := ρ_k + L·sin g_k (the ray hits the unit segment iff
|c_k| < cos g_k) and, in `record.W`, the prefix window width after fan k.

THE HALF-TURN REDUCTION (derived from the tracer's own definitions; `halfturn` checks them):
  (I1) x·M_k = m_k + g_k/π, m_k ∈ ℤ, m_k ≡ k−1 (mod 2)      ⇒ mbar = (max m ± ½)/x
  (I2) m_k − m_{k−1} = sign(ρ_k)                              (m_{−1} = 0: the scan direction IS a half-turn)
  (I3) |g_k + g_{k+1}| < 2α  ⟺  |x·n_k − odd| < x, n_k := M_k + M_{k+1}   (hit at k and k+1 ⊕ drift update)
  (I4) sign ρ_k = sign ρ_{k+1} ⟺ L|sin g_k| < |c_k|          (ρ_{k±} = c_k ∓ L sin g_k)
  (D)  a stream at level j (m_{k−1}, m_k = j, m_{k+1} monotone) forces M_k = round(j/x) and
       |c_k| ∈ (L sin(α(1−2δ_j)), cos(α(1−2δ_j))), δ_j := ½ − ‖j/x‖ — length sin(2αδ_j)/sin α.

Modes: look · coarse (mirror runs) · cplx (factor complexity) · records · halfturn (I1–I4 check) ·
stream (per-level streams) · peaks (‖m_max/x‖ vs uniform; writes data/s659_peaks.json) · recwin.

RECORDED, not pre-registered (exploration that produced the identities).
PRIOR ART: rulings --grep denjoy/koksma/cocycle/mirror/half-turn/pair sum/reflection centre/ostrowski;
ledgers grep denjoy|koksma|cocycle|mirror → (I1) is the float-frame twin of [WFLOOR-112]'s phase identity
Ω_f = (f−1)π + 2E_fα; M ≥ 1 is [WFLOOR-166]; (I2)–(I4), (D) → none.
DATA: data/s656_winding_deep.json (the 40 x, branches w > 1e-6) — re-traced, nothing re-measured.
"""
import json
import math
import sys

import numpy as np
from numba import njit

PI = math.pi


@njit(cache=True)
def _wrap(g):
    return (g + PI) % (2 * PI) - PI


@njit(cache=True)
def _record(s, alpha, maxfan, Ms, gs, rhos, Ws):
    L = 1.0 / math.tan(alpha)
    mtop = int(PI / alpha) + 2
    f, comp = 0.0, 0.0
    M = 0
    lo, hi = 0.0, 1.0
    for k in range(maxfan):
        rho = s + f
        sig = 1 if rho > 0 else -1
        par = PI if k % 2 == 1 else 0.0
        found = False
        Mo, g = 0, 0.0
        for m in range(1, mtop):
            Mo = M + sig * m
            g = _wrap(par + 2 * alpha * Mo - PI)
            if abs(g) < PI / 2 and abs(-L * math.tan(g) - rho / math.cos(g)) < 1:
                found = True
                break
        if not found:
            return -k
        Ms[k] = Mo
        gs[k] = g
        rhos[k] = rho
        if sig > 0 and -f > lo:
            lo = -f
        if sig < 0 and -f < hi:
            hi = -f
        cc = 1.0 / math.cos(g)
        b = -L * math.tan(g) - f * cc
        r0, r1 = (b - 1) / cc, (b + 1) / cc
        if min(r0, r1) > lo:
            lo = min(r0, r1)
        if max(r0, r1) < hi:
            hi = max(r0, r1)
        Ws[k] = hi - lo
        if k % 2 == 1 and Mo == 0:
            return k + 1
        y = 2 * L * math.sin(g) - comp
        t = f + y
        comp = (t - f) - y
        f = t
        M = Mo
    return -maxfan


def record(s, x, maxfan=10**7):
    al = x * PI / 2
    Ms = np.zeros(maxfan, np.int64)
    gs = np.zeros(maxfan)
    rhos = np.zeros(maxfan)
    Ws = np.zeros(maxfan)
    nf = _record(s, al, maxfan, Ms, gs, rhos, Ws)
    if nf <= 0:
        raise RuntimeError('no return within %d fans' % maxfan)
    L = 1 / math.tan(al)
    record.W = Ws[:nf].copy()      # prefix window width after fan k (fan_sweep's running max/min)
    return Ms[:nf].copy(), gs[:nf].copy(), rhos[:nf].copy(), rhos[:nf] + L * np.sin(gs[:nf])


def store_rows():
    return json.load(open('data/s656_winding_deep.json'))['rows']


def branches(row):
    return [tuple(b) for b in json.loads(row['branches'])] if isinstance(row['branches'], str) else row['branches']


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'look'
    rows = store_rows()
    if mode == 'look':
        row = rows[int(sys.argv[2]) if len(sys.argv) > 2 else 0]
        x = float(row['x'])
        br = sorted(branches(row), key=lambda b: -b[3])[:3]
        for lo, hi, nf, mbar, *_ in br:
            M, g, rho, c = record((lo + hi) / 2, x)
            n = M[:-1] + M[1:]
            print('x %.6f w %.2e nf %d mbar %d  (rec nf %d mbar %d)' % (x, hi - lo, nf, mbar, len(M), np.abs(M).max()))
            print('  M[:60]', M[:60].tolist())
            print('  n[:60]', n[:60].tolist())
    if mode == 'coarse':
        # coarse mirror walk: J_k := floor(x*M_k) (basin), run-length encoded
        row = rows[int(sys.argv[2]) if len(sys.argv) > 2 else 0]
        x = float(row['x'])
        br = sorted(branches(row), key=lambda b: -b[3])[0]
        M, g, rho, c = record((br[0] + br[1]) / 2, x)
        n = M[:-1] + M[1:]
        J = np.floor(x * M).astype(int)
        # mirror index of each pair: n*x ≈ 2j+1
        jm = np.rint((n * x - 1) / 2).astype(int)
        print('x %.6f 1/x %.4f nf %d mbar %d  max|n x - odd| %.3f' % (x, 1 / x, len(M), np.abs(M).max(),
              np.abs(n * x - (2 * jm + 1)).max()))
        ch = np.flatnonzero(np.diff(jm)) + 1
        runs = np.split(jm, ch)
        seq = [(int(r[0]), len(r)) for r in runs]
        print('mirror runs', len(seq), ' first 80:', seq[:80])
        jv = np.array([s[0] for s in seq])
        print('mirror steps', sorted(set(np.diff(jv).tolist())), ' max mirror', jv.max(), 'min', jv.min())
    if mode == 'cplx':
        # factor complexity p(n) of the translation-invariant letter Δn_k = n_k − n_{k−1} (= M_{k+1} − M_{k−1})
        idx = [int(a) for a in sys.argv[2].split(',')] if len(sys.argv) > 2 else [0]
        for i in idx:
            row = rows[i]
            x = float(row['x'])
            br = sorted(branches(row), key=lambda b: -b[3])[0]
            M, g, rho, c = record((br[0] + br[1]) / 2, x)
            n = M[:-1] + M[1:]
            d = np.diff(n)
            alph = sorted(set(d.tolist()))
            code = {v: j for j, v in enumerate(alph)}
            s = bytes(code[v] for v in d.tolist()) if len(alph) < 256 else None
            ps = []
            for L in (1, 2, 4, 8, 16, 32, 64, 128, 256):
                ps.append(len({s[j:j + L] for j in range(len(s) - L + 1)}))
            print('seed %s x %.5f nf %d mbar %d |alph| %d  p(L) L=1..256:' % (row['seed'], x, len(M), np.abs(M).max(), len(alph)), ps)
    if mode == 'records':
        # running-max records of M along the first half of the deepest branch (≈ the non-periodic orbit)
        idx = [int(a) for a in sys.argv[2].split(',')] if len(sys.argv) > 2 else [0]
        for i in idx:
            row = rows[i]
            x = float(row['x'])
            key = 3 if (len(sys.argv) > 3 and sys.argv[3] == 'mbar') else 2
            br = sorted(branches(row), key=lambda b: -b[key])[0]
            M, g, rho, c = record((br[0] + br[1]) / 2, x, maxfan=int(br[2]) + 10)
            h = len(M) // 2
            a, y = [], x
            for _ in range(14):
                y = 1 / y; a.append(int(y)); y -= int(y)
            qs = [1, a[0]]
            for ai in a[1:]:
                qs.append(ai * qs[-1] + qs[-2])
            R, rec = 0, []
            for k in range(h):
                if M[k] > R:
                    R = int(M[k]); rec.append((k, R))
            print('seed %s x %.5f nf %d mbar %d cf %s' % (row['seed'], x, len(M), np.abs(M).max(), a[:10]))
            print('   q', qs[:11])
            print('   records (k, M):', rec)
    if mode == 'halfturn':
        # verify (I1)-(I4) on every branch w > wmin of the first nx store rows
        nx = int(sys.argv[2]) if len(sys.argv) > 2 else 10
        wmin = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-5
        tot = dict(br=0, fans=0, par=0, step=0, sgn=0, i3=0, i4=0, mb=0, Mpos=0)
        for row in rows[:nx]:
            x = float(row['x'])
            al = x * PI / 2
            L = 1 / math.tan(al)
            for lo, hi, nf, mbar, *_ in branches(row):
                if hi - lo < wmin:
                    continue
                M, g, rho, c = record((lo + hi) / 2, x, maxfan=int(nf) + 10)
                k = np.arange(len(M))
                m = x * M - g / PI
                mi = np.rint(m).astype(np.int64)
                assert np.abs(m - mi).max() < 1e-6
                tot['br'] += 1; tot['fans'] += len(M)
                tot['par'] += int(np.sum((mi - (k - 1)) % 2 == 0))
                mprev = np.concatenate([[0], mi[:-1]])
                dm = mi - mprev
                tot['step'] += int(np.sum(np.abs(dm) == 1))
                tot['sgn'] += int(np.sum(dm == np.sign(rho)))
                tot['i3'] += int(np.sum(np.abs(g[:-1] + g[1:]) < 2 * al))
                # (I4): m_{k+2}-m_k = 2 sign(c_k) [L|sin g_k| < |c_k|], for k with k+1 < nf ; m_{k+1}-m_k uses rho_{k+1}, rho_k...
                # with m_k - m_{k-1} = sign(rho_k): m_{k+1}-m_{k-1} = sign(rho_k)+sign(rho_{k+1})
                pred = np.where(L * np.abs(np.sin(g[:-1])) < np.abs(c[:-1]), 2 * np.sign(c[:-1]), 0)
                tot['i4'] += int(np.sum(np.sign(rho[:-1]) + np.sign(rho[1:]) == pred)) + 1
                tot['mb'] += int(abs(np.abs(M).max() * x - np.abs(mi).max()) <= 0.5)
                tot['Mpos'] += int(M.min() >= 0 and (M[:-1] >= 1).all())
        print(tot)
    if mode == 'stream':
        # streaming fans (L|sin g_k| < |c_k|): level j = m_k, direction sign c_k, |c_k|, ‖j·G(x)‖; per branch summary
        idx = [int(a) for a in sys.argv[2].split(',')] if len(sys.argv) > 2 else [0]
        for i in idx:
            row = rows[i]
            x = float(row['x']); al = x * PI / 2; L = 1 / math.tan(al)
            y = 1 / x % 1
            br = sorted(branches(row), key=lambda b: -b[3])[0]
            M, g, rho, c = record((br[0] + br[1]) / 2, x, maxfan=int(br[2]) + 10)
            mi = np.rint(x * M - g / PI).astype(np.int64)
            st = np.flatnonzero(L * np.abs(np.sin(g)) < np.abs(c))
            h = len(M) // 2
            st = st[st < h]
            up = st[c[st] > 0]; dn = st[c[st] < 0]
            print('seed %s x %.5f y %.4f mbar %d mmax %d nf %d | stream fans in 1st half: up %d down %d' % (
                row['seed'], x, y, np.abs(M).max(), mi.max(), len(M), len(up), len(dn)))
            # per level crossings upward (stream up at level j means m goes j-1 -> j+1)
            lv_up = np.bincount(mi[up], minlength=mi.max() + 2)
            lv_dn = np.bincount(mi[dn], minlength=mi.max() + 2)
            ally = np.array([abs(((j / x) + .5) % 1 - .5) for j in range(mi.max() + 2)])
            print('   level j: up/down stream counts, ‖j/x‖ :')
            print('   ', [(j, int(lv_up[j]), int(lv_dn[j]), round(float(ally[j]), 3)) for j in range(0, mi.max() + 2)])
            print('   |c| at up-streams: median %.3f min %.3f ;  bounce-fan |c| median %.3f' % (
                np.median(np.abs(c[up])), np.abs(c[up]).min(), np.median(np.abs(c[:h]))))
    if mode == 'peaks':
        # where does the half-turn walk turn back? ‖(m_max)/x‖ (the level never streamed) vs the uniform baseline 0.25
        nx = int(sys.argv[2]) if len(sys.argv) > 2 else 40
        wmin = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-5
        out = []
        for row in rows[:nx]:
            x = float(row['x'])
            for lo, hi, nf, mbar, *_ in branches(row):
                if hi - lo < wmin or nf > 3e6:
                    continue
                M, g, rho, c = record((lo + hi) / 2, x, maxfan=int(nf) + 10)
                mi = np.rint(x * M - g / PI).astype(np.int64)
                mm = int(mi.max())
                d = lambda j: abs((j / x + .5) % 1 - .5)
                out.append((x, hi - lo, mm, d(mm), d(mm + 1), d(max(mm - 1, 1))))
        a = np.array(out)
        big = a[:, 2] >= 5
        print('branches %d (m_max>=5: %d)' % (len(a), big.sum()))
        for name, col in (('‖m_max/x‖', 3), ('‖(m_max+1)/x‖', 4), ('‖(m_max-1)/x‖', 5)):
            v = a[big, col]
            print('  %-15s mean %.3f  median %.3f  frac>0.35 %.2f   (uniform: 0.25, 0.25, 0.30)' % (name, v.mean(), np.median(v), (v > .35).mean()))
        json.dump(out, open('data/s659_peaks.json', 'w'))
    if mode == 'recwin':
        # prefix window W(T_m) at the first visit T_m to each half-turn level m, highest-winding branch per x
        idx = [int(a) for a in sys.argv[2].split(',')] if len(sys.argv) > 2 else [0]
        for i in idx:
            row = rows[i]
            x = float(row['x'])
            br = sorted(branches(row), key=lambda b: -b[3])[0]
            M, g, rho, c = record((br[0] + br[1]) / 2, x, maxfan=int(br[2]) + 10)
            W = record.W
            mi = np.rint(x * M - g / PI).astype(np.int64)
            first = {}
            for k in range(len(mi)):
                if mi[k] not in first:
                    first[int(mi[k])] = k
            ms = sorted(first)
            lw = [(m, first[m], round(float(-np.log10(W[first[m]])), 2)) for m in ms]
            print('seed %s x %.4f final w %.2e (-log10 %.2f) m_max %d' % (row['seed'], x, br[1] - br[0], -np.log10(br[1] - br[0]), ms[-1]))
            print('   (m, T_m, -log10 W(T_m)):', lw)
    if mode == 'closed':
        # (I5) the scan is redundant: M_k = round(m_k/x − arcsin(ρ_k sin α)/(πx)), with m_k = m_{k−1} + sign ρ_k
        nx = int(sys.argv[2]) if len(sys.argv) > 2 else 10
        wmin = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-5
        tot = dict(br=0, fans=0, ok=0, margin_min=1.0)
        for row in rows[:nx]:
            x = float(row['x']); al = x * PI / 2
            for lo, hi, nf, mbar, *_ in branches(row):
                if hi - lo < wmin:
                    continue
                M, g, rho, c = record((lo + hi) / 2, x, maxfan=int(nf) + 10)
                m = np.cumsum(np.sign(rho)).astype(np.int64)
                t = m / x - np.arcsin(np.clip(rho * math.sin(al), -1, 1)) / (PI * x)
                Mc = np.rint(t).astype(np.int64)
                tot['br'] += 1; tot['fans'] += len(M); tot['ok'] += int(np.sum(Mc == M))
                tot['margin_min'] = min(tot['margin_min'], float(np.min(0.5 - np.abs(t - Mc))))
                tot.setdefault('rho_sin_max', 0.0)
                tot['rho_sin_max'] = max(tot['rho_sin_max'], float(np.max(np.abs(rho * math.sin(al)))))
        print(tot)
    if mode == 'passage':
        # μ(m) := launch measure reaching half-turn level m (m_max = round(x·mbar), (I1)); ratio r(m) = μ(m+1)/μ(m)
        # vs the level's environment δ_m = ½ − ‖m/x‖.  Store rows, every branch w > 1e-6.
        pts = []
        for row in rows:
            x = float(row['x'])
            br = branches(row)
            w = np.array([b[1] - b[0] for b in br]); mm = np.rint(x * np.array([b[3] for b in br])).astype(int)
            mu = np.array([w[mm >= m].sum() for m in range(mm.max() + 2)])
            for m in range(1, mm.max()):
                if mu[m] > 3e-5 and mu[m + 1] > 0:
                    pts.append((x, m, 0.5 - abs((m / x + .5) % 1 - .5), math.log(mu[m + 1] / mu[m]), mu[m]))
        a = np.array(pts)
        print('pairs', len(a), ' x', len(set(a[:, 0])))
        bins = [0, .05, .1, .15, .2, .25, .3, .35, .4, .45, .5]
        print('  δ_m bin     n   mean log r   median   frac(r=1)')
        for lo, hi in zip(bins[:-1], bins[1:]):
            s = a[(a[:, 2] >= lo) & (a[:, 2] < hi)]
            if len(s):
                print('  [%.2f,%.2f) %4d   %7.3f   %7.3f   %.2f' % (lo, hi, len(s), s[:, 3].mean(), np.median(s[:, 3]), (s[:, 3] > -1e-12).mean()))
        # per x: decay rate of log μ vs m, and the 'environment prediction' Σ_j f(δ_j) with f = binned mean
        json.dump(pts, open('data/s659_passage.json', 'w'))
    if mode == 'runs':
        # maximal monotone runs of the half-turn walk (consecutive streams) on every branch w > wmin: longest run vs m_max
        nx = int(sys.argv[2]) if len(sys.argv) > 2 else 40
        wmin = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-5
        res = []
        for row in rows[:nx]:
            x = float(row['x'])
            a, yv = [], x
            for _ in range(12):
                yv = 1 / yv; a.append(int(yv)); yv -= int(yv)
            for lo, hi, nf, mbar, *_ in branches(row):
                if hi - lo < wmin or nf > 3e6:
                    continue
                M, g, rho, c = record((lo + hi) / 2, x, maxfan=int(nf) + 10)
                sg = np.sign(rho).astype(np.int64)
                ch = np.flatnonzero(np.diff(sg)) + 1
                lens = np.diff(np.concatenate([[0], ch, [len(sg)]]))
                mi = np.rint(x * M - g / PI).astype(np.int64)
                res.append((x, hi - lo, int(mi.max()), int(lens.max()), int(np.sum(lens >= 3)), a[:8]))
        mm = np.array([r[2] for r in res]); L = np.array([r[3] for r in res])
        print('branches', len(res))
        for lo_, hi_ in ((5, 10), (10, 20), (20, 40), (40, 200)):
            s = (mm >= lo_) & (mm < hi_)
            if s.sum():
                print('  m_max in [%d,%d): n %d  longest run med %d max %d  | longest/m_max med %.2f' % (lo_, hi_, s.sum(), np.median(L[s]), L[s].max(), np.median(L[s] / mm[s])))
        # does the longest run track a CF digit?  compare with max(a_2..a_8) (digits of G(x))
        amax = np.array([max(r[5][1:]) for r in res])
        print('  corr(log longest run, log max digit a2..a8) = %.2f' % np.corrcoef(np.log(L), np.log(amax))[0, 1])
        print('  per x (first 12): x, max digit, median longest run, median m_max')
        xs = sorted(set(r[0] for r in res))
        for xv in xs[:12]:
            s = [r for r in res if r[0] == xv]
            print('   %.4f  a=%s  run %d  m_max %d' % (xv, s[0][5], np.median([r[3] for r in s]), np.median([r[2] for r in s])))
    if mode == 'longrun':
        # the longest stream of the highest-winding branch per x: start level, length, signed θ_j = {j/x} along it, γ along it
        idx = [int(a) for a in sys.argv[2].split(',')]
        for i in idx:
            row = rows[i]; x = float(row['x']); al = x * PI / 2
            br = sorted(branches(row), key=lambda b: -b[3])[0]
            M, g, rho, c = record((br[0] + br[1]) / 2, x, maxfan=int(br[2]) + 10)
            sg = np.sign(rho).astype(np.int64)
            mi = np.rint(x * M - g / PI).astype(np.int64)
            ch = np.flatnonzero(np.diff(sg)) + 1
            st = np.concatenate([[0], ch]); en = np.concatenate([ch, [len(sg)]])
            j = int(np.argmax(en - st)); a0, a1 = int(st[j]), int(en[j])
            th = [((int(mm) / x + .5) % 1) - .5 for mm in mi[a0:a1]]
            gam = np.arcsin(np.abs(rho[a0:a1]) * math.sin(al)) / (PI * x)
            yv = 1 / x % 1; ay, z = [], yv
            for _ in range(8):
                z = 1 / z; ay.append(int(z)); z -= int(z)
            print('seed %s x %.5f y=G(x) %.4f cf(y) %s | m_max %d | longest stream len %d, levels %d..%d' % (
                row['seed'], x, yv, ay, mi.max(), a1 - a0, mi[a0], mi[a1 - 1]))
            print('   θ_j :', ' '.join('%+.2f' % t for t in th[:60]))
            print('   Γ_j :', ' '.join('%.2f' % t for t in gam[:60]))
