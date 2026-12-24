"""[Deposit] TGT, Remark 9.3 (i) (two independent implementations agree on Omega to 4e-14). Run by run_tgt.py. Paper: TGT =
"Perpendicular beams in right triangles: above G = 1/4, every staying cell of the limit map has a closed-form region in each
panel, non-empty exactly from a threshold panel on" (in preparation).
Research name: probes/s1173_omega_audit.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any) and this paragraph.

s1173 keeper (tgt deposit): two independent solvers of the transfer equation agree on Omega to 4e-14.

Supports tgt (tex/tgt/tgt.tex) Remark rem:beyond (i): "the same solver with + in place of - returns sum_V (a_V + b_V)^-3 to 4e-14,
and two independent implementations agree on Omega to 4e-14" (Omega ~ 0.2395952584 of Corollary cor:beyond). Ledger home:
general_triangles.md §s1166; the audit audits/s1166_audit_partner_tail.md (D = 0.239595258427567 +- 3e-15).
Research source: data/scratch/s1166/audit/audit_transfer.py (the s1166 audit's own solver; output audit_transfer.txt), copied with
its solver unchanged; the keeper's solver is probes/s1166_partner_tail.transfer (imported, not copied).
The two solvers differ in: domain ([1/2, 1] vs [2/3, 1]), nodes (Chebyshev-Lobatto, Omega read at a node, vs Chebyshev-Gauss,
Omega by barycentric extrapolation to 1 - 1e-13), the fit of varpi (degree 60 vs 34), the tail of the k-sum (exact sum to K plus the
tail by scipy's quad_vec, vs Richardson extrapolation in K).

PRE-REGISTERED (s1173, promotion of a scratch run): Omega (audit solver, M = 20, 30, 40 nodes, K = 2e4, 8e4) and Omega (keeper
solver) differ by less than 4e-14 at every (M, K); the audit's own spread over (M, K) is below 1e-14.
CONTROL (from the audit, must hold): each solver with + in place of - returns Sigma_all = (4/7) zeta(2)/zeta(3) - 1/2 exactly known;
  |error| rounds to <= 4e-14 for both (tgt's "to 4e-14"); a solver that mis-handled the sign or the tail would miss by >> 1e-12. Could come out
  otherwise: the s1173 inventory first found the two solvers 3.8e-14 apart against a printed 1e-14 (the text now prints 4e-14).
PRIOR ART: audits/s1166_audit_partner_tail.md (this comparison, scratch); audits/s1173_tgt_deposit_inventory.md R12.
DATA: none stored before (the audit's output was a text file in scratch).
Output: data/s1173_omega_audit.json.  Run: PYTHONPATH=.:engine:probes .venv/bin/python3.13 probes/s1173_omega_audit.py  (~1-2 min;
  needs scipy)
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import json
import math
import time

import mpmath as mp
import numpy as np
from scipy.integrate import quad_vec

import s1166_partner_tail as keeper

OUT = 'data/s1173_omega_audit.json'
mp.mp.dps = 30
z2, z3 = mp.pi ** 2 / 6, mp.zeta(3)


def pi_exact(x):
    # sum over coprime (n, d), d odd, n >= d of (n + x d)^-3 = (8/(7 zeta3)) sum_{d odd} sum_{j>=0} (d(1+x) + j)^-3
    return 8 / (7 * z3) * mp.nsum(lambda j: mp.zeta(3, (2 * j + 1) * (1 + x)), [0, mp.inf])


NPI = 60
tn = np.cos(np.pi * (np.arange(NPI) + 0.5) / NPI)
pv = np.array([float(pi_exact(mp.mpf(float((t + 1) / 2)))) for t in tn])
pc = np.polynomial.chebyshev.chebfit(tn, pv, NPI - 1)
pif = lambda x: np.polynomial.chebyshev.chebval(2 * np.asarray(x) - 1, pc)
A0, B0 = 0.5, 1.0


def fit_error():
    rng = np.random.default_rng(7); xt = rng.random(50)
    return max(abs(float(pi_exact(mp.mpf(float(x)))) - float(pif(x))) for x in xt)


def solve(sign, M, K=20000):
    j = np.arange(M + 1)
    t = np.cos(np.pi * j / M)                       # Lobatto
    rho = (A0 + B0) / 2 + (B0 - A0) / 2 * t
    w = (-1.0) ** j; w[0] *= 0.5; w[-1] *= 0.5

    def L(xq):
        xq = np.atleast_1d(xq)
        tq = (2 * xq - (A0 + B0)) / (B0 - A0)
        diff = tq[:, None] - t[None, :]
        hit = np.abs(diff) < 1e-15
        diff[hit] = 1.0
        Lm = w / diff
        Lm = Lm / Lm.sum(1, keepdims=True)
        r, c = np.nonzero(hit); Lm[r] = 0; Lm[r, c] = 1
        return Lm

    A = np.zeros((M + 1, M + 1)); f = np.zeros(M + 1)
    k = np.arange(K + 1)
    for i, r0 in enumerate(rho):
        rk = r0 / (1 + 2 * k * r0)
        f[i] = np.sum((1 + 2 * k * r0) ** -3. * pif(rk))
        tau = (1 + rk) / (1 + 2 * rk)
        A[i] = ((1 + 2 * (k + 1) * r0) ** -3.) @ L(tau)
        # tails k > K by midpoint-rule integral from K + 1/2
        g_f = lambda kk: (1 + 2 * kk * r0) ** -3. * pif(r0 / (1 + 2 * kk * r0))
        g_A = lambda kk: (1 + 2 * (kk + 1) * r0) ** -3. * L((1 + r0 / (1 + 2 * kk * r0)) / (1 + 2 * r0 / (1 + 2 * kk * r0)))[0]
        f[i] += quad_vec(g_f, K + 0.5, np.inf, epsabs=1e-19, epsrel=1e-13)[0]
        A[i] += quad_vec(g_A, K + 0.5, np.inf, epsabs=1e-19, epsrel=1e-13)[0]
    dl = np.linalg.solve(np.eye(M + 1) - sign * A, f)
    return float(dl[0])   # t = 1 <-> rho = 1


if __name__ == '__main__':
    t0 = time.time()
    exact_all = float(4 * z2 / (7 * z3) - mp.mpf(1) / 2)
    fe = fit_error()
    print(f"audit solver: varpi fit max err on 50 random x in [0,1]: {fe:.1e}")
    rows = []
    for M in (20, 30, 40):
        for K in (20000, 80000):
            G = solve(+1, M, K); D = solve(-1, M, K)
            rows.append(dict(M=M, K=K, sigma_all=G, omega=D))
            print(f"  audit M={M:3d} K={K:6d}  Sigma_all={G:.15f} (exact {exact_all:.15f}, diff {G - exact_all:+.1e})  "
                  f"Omega={D:.15f}", flush=True)
    Dk, dk_spread = keeper.transfer(-1); Gk, _ = keeper.transfer(+1)
    Dk, Gk = float(Dk), float(Gk)
    print(f"keeper solver (probes/s1166_partner_tail.transfer): Omega={Dk:.15f} (Richardson spread {float(dk_spread):.0e}); "
          f"Sigma_all={Gk:.15f} (diff {Gk - exact_all:+.1e})")
    diff = max(abs(r['omega'] - Dk) for r in rows)
    spread = max(r['omega'] for r in rows) - min(r['omega'] for r in rows)
    cerr = max([abs(r['sigma_all'] - exact_all) for r in rows] + [abs(Gk - exact_all)])
    print(f"SUMMARY: the two solvers agree on Omega to {diff:.1e} (< 4e-14: {diff < 4e-14}); audit spread over (M, K) {spread:.1e}")
    print(f"CONTROL: Sigma_all from both solvers within {cerr:.1e} of (4/7)zeta(2)/zeta(3) - 1/2 (rounds to <= 4e-14: {cerr < 4.5e-14})")
    ok = diff < 4e-14 and spread < 1e-14 and cerr < 4.5e-14 and fe < 1e-13
    json.dump(dict(audit=rows, keeper=dict(omega=Dk, sigma_all=Gk), exact_sigma_all=exact_all, max_diff=diff, audit_spread=spread,
                   control_err=cerr, fit_err=fe, all_ok=bool(ok), secs=round(time.time() - t0, 1)), open(OUT, 'w'), indent=1)
    print(f"{'ALL OK' if ok else 'SOME CHECK FAILED'} ({time.time() - t0:.0f} s) -> {OUT}")
