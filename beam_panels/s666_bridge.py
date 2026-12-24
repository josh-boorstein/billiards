"""[Deposit] Library module of the TGT scripts (their import closure). Paper: TGT = "Perpendicular beams in right triangles: above G
= 1/4, every staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on"
(in preparation).
Research name: probes/s666_bridge.py, copied verbatim except this paragraph and, if it had one, its research sys.path line
(replaced by the import of _setup). A library: it is imported by the TGT scripts, not run.

s666 — the finite-a₁ bridge is EXACT: each T_G word's exact cell is a closed-form interval. Queue s663-b; §s666.

OBJECT. The exact fan IET (computational_findings.md §185 (13), probes/s659_iet.orbit) at x = 1/(a₁ + G), a = πx/2:
    (m, u) ↦ (m', u − 2cos a·sin(πx c)),   m' = m + sgn u,   c = m'/x − round(m'/x − Γ) ∈ ℤ + m'G,   Γ := arcsin(u)/(πx),
with leg launch u₀ = s·sin a. The limit map T_G (§s662 (1)) is (m, Γ) ↦ (m', Γ − 2c) with the SAME label c (nearest point
of ℤ + m'G to Γ) and launch Γ₀ = s/2. DERIVED (s666, by hand, before this probe):
 (i)  the exact label pieces in u are (sin(πx(c − ½)), sin(πx(c + ½))) — T_G's cuts Γ = c ± ½ pushed through u = sin(πxΓ) —
      and the sign cut is u = 0 ⟺ Γ = 0; so a label WORD (sgn_k, c_k) means the same thing in both maps;
 (ii) along a fixed word the exact orbit is u_k = u₀ + D_k, D_k = −2cos a Σ_{i<k} sin(πx c_i) — so the exact cell of the
      word is the INTERVAL ∩_k {s : s sin a + D_k ∈ piece_k ∩ sign_k}, endpoints closed-form trigonometric;
 (iii) the exact map is reversible: with J(m, u) = (−m − sgn u, u), (T J)² = id whenever πx(|c| + ½) < π/2 on the labels
      used (the image of piece c is piece −c: sin(πx(c ± ½)) − 2cos a sin(πxc) = −sin(πx(c ∓ ½))); the fold set
      Fix(J T) = {m = −sgn u, c = 0} is a LABEL event, so the first fold n, hence the period 2n + 2, is a word invariant;
 (iv) rigorous certificate: e_k := u_k − sin(πxΓ_k) (Γ_k the T_G orbit) = e₀ + Σ_{i<k} 2 sin(πxc_i)[cos(πxφ_i) − cos a]
      EXACTLY while the words agree (φ_i = Γ_i − c_i), with e₀ = s sin a − sin(as) ∈ [−(πx)³(s − s³)/48, 0] and
      0 ≤ cos(πxφ) − cos a ≤ (πx)²(¼ − φ²)/2; so |e_k| ≤ πx·D_k^Γ, D_k^Γ := (πx)²[(s − s³)/48 + Σ_{i<k}|c_i|(¼ − φ_i²)],
      and the word (hence the fan count) agrees if D_k^Γ < dist_k·cos(πx(M + 1)) for all k ≤ n (M = max|Γ_k|) and
      2(M + 1) < a₁ + G.

PRE-REGISTERED (s666, written before any mode was first run):
 (A) `rev` — (T J)² = id at finite x: 20 000 random states (a₁ ∈ {1, …, 64}, G ∈ (0, 1), m ∈ [−20, 20], u with every label
     inside the domain), |Δu| < 1e-11 and m restored: 0 failures. Could fail: (iii) wrong.
 (B) `cell` — launches with G uniform in (0, 1), s uniform in (0, 1), a₁ ∈ {3, 4, 5, 8, 16, 32, 64, 128} (1500 each), limit
     word to its first fold (cap 10⁶ steps; skipped if capped or the domain 2|c_k| + 1 < a₁ + G fails): the closed-form
     interval (ii) predicts membership; scored against the exact orbit's own labels step by step. Pass: (B1) inside ⟺
     the exact labels equal T_G's through step n, 0 mismatches except launches within 1e-9 (in s) of an interval end
     (reported); (B2) inside ⟹ exact period (s659_iet.orbit) = T_G's period 2n + 2, 0 misses, at EVERY a₁ incl. 3, 4;
     (B3) outside ⟹ the first exact label divergence happens at the step whose constraint the interval violates first,
     0 mismatches. Could fail: a piece boundary not at sin(πx(c ± ½)), a label convention off, the launch formula off,
     or a fold that is not a label event (B2).
 (C) `cell`, same rows — (iv)'s rigorous certificate ⊂ inside: 0 certified launches outside the interval. Descriptive:
     certified fraction per a₁ beside §s664 (8)'s first-order criterion and the true inside fraction.
PRIOR ART: computational_findings.md §185 (13) (the exact fan IET; pieces I_g = (−sin(g+α), sin(α−g)) ↦ −I_g; Lebesgue
preserving on the bands Ω) and §185 (14) (s660 interval propagation of first-exit pieces); cf_width_laws.md §s663 (12)
(c is T_G's label, the cuts are exact, the first-order shift formula), §s663 (1) (T_G's reversibility; the billiard's
time reversal at finite x is classical, used in computational_findings / §s358 [WFLOOR-179]), §s664 (8) (the first-order
certificate, measured). rulings.py --grep reversib / finite a1 / exact cell / piecewise translation / closed form
endpoint / s659 / fan IET / remainder / certificate → nothing on the exact-cell-of-a-T_G-word identity → none.
SCORER FIX (s666, after the first `cell` run, before any re-run): (B3) as first coded compared the divergence step with
the BINDING step of the interval (the tightest end, klo/khi) instead of the EARLIEST violated step the registration names
— 19–106 "mismatches" per a₁, all from that; B1, B2, C were 0 on that run. Re-scored with `earliest_violation`.
DATA: data_index.py --grep finite → none; data/s664_excursion.json holds per-a₁ tallies, not per-launch words.

POST HOC (`shift`, after (B)+(C) passed): the corollary's endpoint bound |exact − limit| ≤ η, scored per a₁.\n\nUsage: python3.13 probes/s666_bridge.py [rev|cell|shift]  → data/s666_bridge.json
"""
import json
import math
import random
import sys

import numpy as np
from numba import njit

import _setup  # noqa: F401,E402  (deposit: replaces the research sys.path line)
from s659_iet import orbit  # noqa: E402

OUT = 'data/s666_bridge.json'
PI = math.pi


@njit(cache=True)
def tex(m, u, x):
    """one exact fan step; returns (m', u', c, M) with c = m'/x − M."""
    a = PI * x / 2
    mp = m + 1 if u > 0 else m - 1
    M = round(mp / x - math.asin(u) / (PI * x))
    c = mp / x - M
    return mp, u - 2 * math.cos(a) * math.sin(PI * x * c), c, M


@njit(cache=True)
def rev_check(n, seed):
    np.random.seed(seed)
    bad = 0
    worst = 0.0
    done = 0
    while done < n:
        a1 = np.random.randint(1, 65)
        G = np.random.random()
        x = 1.0 / (a1 + G)
        m = np.random.randint(-20, 21)
        u = 2 * np.random.random() - 1
        # J then T
        sg = 1 if u > 0 else -1
        m1, u1, c1, _ = tex(-m - sg, u, x)
        if 2 * abs(c1) + 1 >= 1 / x or abs(u1) >= 1:
            continue
        sg1 = 1 if u1 > 0 else -1
        m2, u2, c2, _ = tex(-m1 - sg1, u1, x)
        if 2 * abs(c2) + 1 >= 1 / x:
            continue
        done += 1
        d = abs(u2 - u)
        if d > worst:
            worst = d
        if m2 != m or d > 1e-11:
            bad += 1
    return bad, worst


@njit(cache=True)
def limit_word(G, s, a1, cap):
    """T_G orbit from (0, s/2) to its first fold (m = −sgn Γ, |Γ| < ½ ⟺ label c = 0 at m' = 0).
    returns (n, ok, sg[], ci[], mp[], gam[]) — label c_k = ci_k + mp_k·G; ok = 0 at the cap or a domain failure."""
    sg = np.zeros(cap, np.int64)
    ci = np.zeros(cap, np.int64)
    mpa = np.zeros(cap, np.int64)
    gam = np.zeros(cap)
    g0 = s / 2
    m, A, B = 0, 0, 0
    for k in range(cap):
        g = g0 + A + B * G
        sk = 1 if g > 0 else -1
        mp = m + sk
        fl = math.floor(mp * G)
        y = g - (mp * G - fl)
        N = math.ceil(y - 0.5)
        sg[k] = sk
        ci[k] = N - fl
        mpa[k] = mp
        gam[k] = g
        c = (N - fl) + mp * G
        if 2 * abs(c) + 1 >= a1 + G:
            return k, 0, sg, ci, mpa, gam
        if mp == 0 and N - fl == 0:            # the fold: label c = 0 at level m' = 0
            return k, 1, sg, ci, mpa, gam
        A -= 2 * (N - fl)
        B -= 2 * mp
        m = mp
    return cap, 0, sg, ci, mpa, gam


@njit(cache=True)
def exact_interval(G, a1, n, sg, ci, mpa):
    """closed-form exact cell (ii) of the word in s; also the step index that binds each end."""
    x = 1.0 / (a1 + G)
    a = PI * x / 2
    sa = math.sin(a)
    ca = math.cos(a)
    lo, hi = 0.0, 1.0
    klo, khi = -1, -1
    D = 0.0
    for k in range(n + 1):
        c = ci[k] + mpa[k] * G
        L = math.sin(PI * x * (c - 0.5))
        R = math.sin(PI * x * (c + 0.5))
        if sg[k] > 0:
            L = max(L, 0.0)
        else:
            R = min(R, 0.0)
        l, h = (L - D) / sa, (R - D) / sa
        if l > lo:
            lo, klo = l, k
        if h < hi:
            hi, khi = h, k
        D -= 2 * ca * math.sin(PI * x * c)
    return lo, hi, klo, khi


@njit(cache=True)
def earliest_violation(G, a1, s, n, sg, ci, mpa):
    """(B3) the earliest step k whose constraint in (ii) excludes s (−1 if none)."""
    x = 1.0 / (a1 + G)
    a = PI * x / 2
    sa = math.sin(a)
    ca = math.cos(a)
    D = 0.0
    for k in range(n + 1):
        c = ci[k] + mpa[k] * G
        L = math.sin(PI * x * (c - 0.5))
        R = math.sin(PI * x * (c + 0.5))
        if sg[k] > 0:
            L = max(L, 0.0)
        else:
            R = min(R, 0.0)
        if not (L - D) / sa < s < (R - D) / sa:
            return k
        D -= 2 * ca * math.sin(PI * x * c)
    return -1


@njit(cache=True)
def exact_divergence(G, a1, s, n, sg, ci, mpa):
    """run the exact map from the leg launch; first step k ≤ n whose label differs from the word (−1 if none)."""
    x = 1.0 / (a1 + G)
    m, u = 0, s * math.sin(PI * x / 2)
    for k in range(n + 1):
        sk = 1 if u > 0 else -1
        mp, u2, c, M = tex(m, u, x)
        Mw = mpa[k] * a1 - ci[k]               # the word's label: c = m'/x − M ⟹ M = m'a₁ − ci
        if sk != sg[k] or mp != mpa[k] or M != Mw:
            return k
        m, u = mp, u2
    return -1


@njit(cache=True)
def certificates(G, a1, s, n, ci, mpa, gam):
    """(rigorous (iv), first-order §s664 (8)) — True = certified."""
    x = 1.0 / (a1 + G)
    px2 = (PI * x) ** 2
    M = 0.0
    for k in range(n + 1):
        M = max(M, abs(gam[k]))
    if 2 * (M + 1) >= a1 + G:
        return False, False
    cosM = math.cos(PI * x * (M + 1))
    Dabs = px2 * (s - s ** 3) / 48
    dsig = px2 * (s ** 3 - s) / 48
    rig, fo = True, True
    for k in range(n + 1):
        c = ci[k] + mpa[k] * G
        phi = gam[k] - c
        dist = min(abs(gam[k]), 0.5 - abs(phi))
        if not Dabs < dist * cosM:
            rig = False
        if abs(dsig) >= dist:
            fo = False
        Dabs += px2 * abs(c) * (0.25 - phi * phi)
        dsig += px2 * c * (0.25 - phi * phi)
    return rig, fo


def shift(per=1500, seed=6663, a1s=(3, 4, 8, 16, 64, 256)):
    """POST HOC (after (B)+(C) passed): the corollary — limit cell (lo, hi) vs exact cell, |endpoint shift| ≤ η,
    η = 2(πx)²·β_w / cos(πx(M_w + 1)), β_w = 1/120 + ¼Σ_{k≤n}|c_k|, M_w = max|Γ_k| over the η-widened cell."""
    R = random.Random(seed)
    out = {}
    for a1 in a1s:
        worst, viol, k, ratios = 0.0, 0, 0, []
        tries = 0
        while k < per and tries < 20 * per:
            tries += 1
            G = R.random()
            s = R.uniform(1e-9, 1 - 1e-9)
            n, ok, sg, ci, mpa, gam = limit_word(G, s, a1, 10**6)
            if not ok:
                continue
            x = 1.0 / (a1 + G)
            llo, lhi, E = 0.0, 1.0, 0.0
            for j in range(n + 1):
                c = ci[j] + mpa[j] * G
                L, Rr = c - 0.5, c + 0.5
                if sg[j] > 0:
                    L = max(L, 0.0)
                else:
                    Rr = min(Rr, 0.0)
                llo, lhi = max(llo, 2 * (L - E)), min(lhi, 2 * (Rr - E))
                E -= 2 * c
            elo, ehi, _, _ = exact_interval(G, a1, n, sg, ci, mpa)
            beta = 1 / 120 + 0.25 * sum(abs(ci[j] + mpa[j] * G) for j in range(n + 1))
            Mw = max(abs(gam[j]) for j in range(n + 1))
            eta = 2 * (PI * x) ** 2 * beta
            Mw += eta + abs(s - llo) + abs(lhi - s)            # Γ over the widened cell (crude, upward)
            if 2 * (Mw + 1) >= a1 + G:
                continue
            eta /= math.cos(PI * x * (Mw + 1))
            k += 1
            sh = max(abs(elo - llo) if llo > 0 else 0.0, abs(ehi - lhi) if lhi < 1 else 0.0)
            if sh > eta:
                viol += 1
            worst = max(worst, sh / eta)
        print('a1=%4d  n=%d  max shift/η = %.3f  violations %d' % (a1, k, worst, viol), flush=True)
        out[a1] = dict(n=k, max_ratio=worst, violations=viol)
    return dict(seed=seed, per_a1=out, post_hoc=True)


def cell(per=1500, seed=6661, a1s=(3, 4, 5, 8, 16, 32, 64, 128)):
    R = random.Random(seed)
    out = {}
    tot_bad = 0
    for a1 in a1s:
        t = dict(n=0, skipped=0, inside=0, B1_bad=0, B1_edge=0, B2_bad=0, B3_bad=0, C_bad=0, rig=0, fo=0,
                 inside_agree_period=0, outside_same_period=0)
        tries = 0
        while t['n'] < per and tries < 20 * per:
            tries += 1
            G = R.random()
            s = R.uniform(1e-9, 1 - 1e-9)
            n, ok, sg, ci, mpa, gam = limit_word(G, s, a1, 10**6)
            if not ok:
                t['skipped'] += 1
                continue
            t['n'] += 1
            lo, hi, klo, khi = exact_interval(G, a1, n, sg, ci, mpa)
            inside = lo < s < hi
            kd = exact_divergence(G, a1, s, n, sg, ci, mpa)
            same = kd < 0
            edge = min(abs(s - lo), abs(s - hi)) < 1e-9
            t['inside'] += inside
            if inside != same:
                if edge:
                    t['B1_edge'] += 1
                else:
                    t['B1_bad'] += 1
            x = 1.0 / (a1 + G)
            P, _, _, _ = orbit(0, s * math.sin(PI * x / 2), x, 4 * 10**6)
            if inside:
                if P == 2 * n + 2:
                    t['inside_agree_period'] += 1
                elif not edge:
                    t['B2_bad'] += 1
            else:
                t['outside_same_period'] += P == 2 * n + 2
                # (B3): the first violated constraint step = first divergence step
                kv = earliest_violation(G, a1, s, n, sg, ci, mpa)
                if not edge and kv != kd:
                    t['B3_bad'] += 1
            rig, fo = certificates(G, a1, s, n, ci, mpa, gam)
            t['rig'] += rig
            t['fo'] += fo
            if rig and not inside:
                t['C_bad'] += 1
        bad = t['B1_bad'] + t['B2_bad'] + t['B3_bad'] + t['C_bad']
        tot_bad += bad
        print('a1=%4d  n=%d (skipped %d)  inside %.3f  rigorous-cert %.3f  first-order-cert %.3f | B1 bad %d (edge %d) '
              'B2 bad %d  B3 bad %d  C bad %d | outside but same period %d/%d' % (
                  a1, t['n'], t['skipped'], t['inside'] / t['n'], t['rig'] / t['n'], t['fo'] / t['n'], t['B1_bad'],
                  t['B1_edge'], t['B2_bad'], t['B3_bad'], t['C_bad'], t['outside_same_period'],
                  t['n'] - t['inside']), flush=True)
        out[a1] = t
    verdict = 'PASS' if tot_bad == 0 else 'FAIL'
    print('(B)+(C) → %s' % verdict)
    return dict(seed=seed, per_a1=out, verdict=verdict)


def rev():
    bad, worst = rev_check(20000, 6660)
    verdict = 'PASS' if bad == 0 else 'FAIL'
    print('(A) (T J)^2 = id: %d failures / 20000, max |Δu| = %.2e → %s' % (bad, worst, verdict))
    return dict(seed=6660, n=20000, failures=int(bad), max_du=float(worst), verdict=verdict)


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'cell'
    try:
        store = json.load(open(OUT))
    except (OSError, ValueError):
        store = {}
    store[mode] = {'rev': rev, 'cell': cell, 'shift': shift}[mode]()
    json.dump(store, open(OUT, 'w'), indent=1)
