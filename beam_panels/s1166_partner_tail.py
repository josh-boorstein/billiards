"""[Deposit] TGT, Corollary 9.2 (Omega ~ 0.2395952584, 2c* ~ 0.26059) and Remark 9.3 (i) (the + solver returns sum_V (a_V + b_V)^-3
to 4e-14). Run by run_tgt.py. Paper: TGT = "Perpendicular beams in right triangles: above G = 1/4, every staying cell of the limit
map has a closed-form region in each panel, non-empty exactly from a threshold panel on" (in preparation).
Research name: probes/s1166_partner_tail.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any) and this paragraph.

s1166 keeper: the PARTNER side of the height tail — [TG-PARTNER-TAIL] · PENDING AUDIT.  PRE-REGISTERED (s1166).
Ledger: general_triangles.md §s1166.  Objects: the partner cells C(p) of tgt (Lemma lem:jaffine; T_G IV Thm 2(i)): under
J(e, s) = (2 - e, e - s) (area-preserving, e = 2G) they are p(B) for p = U S V, U in {R,T}*, #T(U) odd, and p(F) / p(F*) for
p in {R,T}* with #T(p) even / odd, F = B ∩ {5e-6 < s < 2-e}, F* = B ∩ {2-e < s < 5e-6}; threshold m >= 2H(p) + 3 (tgt (B2),
Thm thm:pthresh).  D*(k) := area of the partner cells with H(p) > k.  In the zone chart (X, v), y = X - 1:
F = B ∩ {3X-4 < v < 2-X}, F* = B ∩ {2-X < v < 3X-4}; area(U(A)) = ∫∫_A dy dv / (2 (p y + r)^3), (p, r) = (1,1) M_U (§s1165 (2)).
Y_eps ⊂ Z := the partner set seen from parity eps (Y_0 = J(partner region)); m_eps(y) := its fibre length at y.
Claims checked:
  (A) Corner: B ∩ {X <= 4/3} ⊂ F and F* ⊂ {X > 3/2} (exact, Fractions; the (e,s) -> (X,v) line conversion checked at random
      points).
  (B) Fibre lemma: m_1(y) <= 5y and 1 - m_0(y) <= 5y for all y > 0 (grid of 20 000 log-spaced y in [1e-3, 1e3], m_eps from
      the descent with F, F* read off their DEFINING lines, not from (A)).  Also m_0 + m_1 + slivers = 1 (fibre of Z).
      CONTROL that fires: F and F* swapped -> m_1(y)/(5y) > 1 near y = 0.
  (C) c* = (1/8)(1 + 2 Σ_{V'} [O(V') odd] (a'+b')^-3) two ways: brute force (a+b <= 1000, 2000, 4000, Richardson in 1/N)
      and the transfer solver (data/scratch/s1166/transfer.py's method); agree to 1e-7.  CONTROL: the same solver with
      sign + returns Σ_all = (4/7) ζ(2)/ζ(3) - 1/2 to 1e-12.
      ⚠ s1166, disclosed: the first run FAILED (C) on a coding slip in the brute-force extrapolation (d2²/d1 for Aitken's
      d2²/(d1 - d2)); formula fixed, tolerance unchanged.
  (D) Trend (SOFT, reported only): k D*(k) from the exact series D*(k) = Σ_{V in W} [V has S] [O(V) odd] / (4(a+2nb) b^2)
      + Σ_{V in W ∩ {R,T}*} ∫ m_{#T(V)}(y) dy / (2((a+2nb) y + b)^3), n = k + 1 - H(V), for k = 10 ... 160 — rising toward c*.
      Could come out otherwise: a wrong corner (F <-> F*) sends the {R,T}* terms to ~0 and the trend to a lower limit.
      ⚠ s1166 audit 6.2 (FALSE, figures only): the first version integrated m_eps from y = 1e-5 with nothing below, so k D*(k)
      came out low by up to 8e-4 at k = 160 (a bias ∝ k the 'rising' test cannot see); the analytic y < y0 piece is now added.
PRIOR ART: rulings.py --grep zeta(3) -> none; --grep "even continued fraction" -> [LIT-034], [LIT-064] (the ECF map is
  classical; nothing on this sum); --grep partner -> [WFLOOR-*] (rung tilings, other object); general_triangles.md /
  computational_findings.md grepped for 0.1302, 0.0211, 0.2395, 0.6665 -> none; §s1165 (7) names the partner side as not done.
DATA: data_index.py --grep partner -> s472/s549/s373/s360 (mirror-class partners, other object) -> none relevant.
Run: .venv/bin/python3.13 probes/s1166_partner_tail.py   (~2 min)
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import math
import random
from fractions import Fraction as Fr
import numpy as np
import mpmath as mp

Z3 = 1.2020569031595942
Z2 = math.pi ** 2 / 6
C_TREE = Z2 / (7 * Z3)
SIG_ALL = 4 / 7 * Z2 / Z3 - 0.5
OK = True


def report(name, ok, msg):
    global OK
    OK &= ok
    print(f"[{'OK' if ok else 'FAIL'}] {name}: {msg}")


# ---------------------------------------------------------------- (A)
def check_A():
    # line conversion: X = 1/(2-e), v = 1 - X(1-s).  s < 2-e <=> v < 2-X ; s > 5e-6 <=> v > 3X-4
    rnd = random.Random(1)
    bad = 0
    for _ in range(2000):
        e, s = Fr(rnd.randint(1001, 1499), 1000), Fr(rnd.randint(1, 999), 1000)
        X = 1 / (2 - e); v = 1 - X * (1 - s)
        bad += ((s < 2 - e) != (v < 2 - X)) + ((s > 5 * e - 6) != (v > 3 * X - 4))
    # corner: for X in (1, 4/3], B-fibre (max(0,2X-3), min(1,2X-2)) = (0, 2X-2) ⊂ (3X-4, 2-X)
    corner = all(3 * X - 4 <= 0 and 2 * X - 2 <= 2 - X and max(0, 2 * X - 3) == 0
                 for X in [1 + Fr(j, 3000) for j in range(1, 1001)])
    # F* non-empty fibre needs 2-X < 3X-4, i.e. X > 3/2
    fstar = all(not (2 - X < 3 * X - 4) for X in [1 + Fr(j, 2000) for j in range(1, 1001)])
    report('A', bad == 0 and corner and fstar,
           f"line conversion mismatches {bad}/4000; B∩{{X<=4/3}} ⊂ F: {corner}; F* ⊂ {{X>3/2}}: {fstar}")


# ---------------------------------------------------------------- fibre lengths
def seg(lo, hi):
    return np.clip(hi - lo, 0, None)


def pieces(y, swap=False):
    """fibre lengths at y of B, F, F* (0 outside X in (1,2))."""
    X = 1 + y
    inside = (X > 1) & (X < 2)
    blo, bhi = np.maximum(0, 2 * X - 3), np.minimum(1, 2 * X - 2)
    lB = seg(blo, bhi)
    lF = seg(np.maximum(blo, 3 * X - 4), np.minimum(bhi, 2 - X))
    lFs = seg(np.maximum(blo, 2 - X), np.minimum(bhi, 3 * X - 4))
    lB, lF, lFs = [np.where(inside, a, 0.0) for a in (lB, lF, lFs)]
    return (lB, lFs, lF) if swap else (lB, lF, lFs)


def fibre_m(y0, swap=False, wmin=1e-14, maxit=200000):
    """m_0(y), m_1(y), total(y) by the descent: B piece; y>1: S(Z) whole (counted iff parity odd); y<1/2: R^-1; 1/2<y<1: T^-1."""
    y = np.array(y0, float); w = np.ones_like(y); t = np.zeros(y.shape, int)
    m = np.zeros((2,) + y.shape); tot = np.zeros_like(y)
    act = np.ones(y.shape, bool)
    for _ in range(maxit):
        if not act.any(): break
        ya, wa, ta = y[act], w[act], t[act]
        lB, lF, lFs = pieces(ya, swap)
        idx = np.nonzero(act)[0]
        for eps in (0, 1):
            par = eps ^ ta
            m[eps, idx] += wa * np.where(par == 0, lF, lFs)
            m[eps, idx] += wa * np.where((ya > 1) & (par == 1), 1.0, 0.0)
        tot[idx] += wa * lB + wa * (ya > 1)
        Rm, Tm = ya < 0.5, (ya > 0.5) & (ya < 1)
        ny = np.where(Rm, ya / (1 - 2 * ya), np.where(Tm, (1 - ya) / (2 * ya - 1), ya))
        nw = np.where(Rm, wa * (1 - 2 * ya), np.where(Tm, wa * (2 * ya - 1), 0.0))
        t[idx] = ta ^ Tm
        y[idx], w[idx] = ny, nw
        act[idx] = (ya < 1) & (nw > wmin)
    return m[0], m[1], tot


# ---------------------------------------------------------------- (B)
def check_B():
    y = np.exp(np.linspace(math.log(1e-3), math.log(1e3), 20000)) * (1 + 1e-9 * math.pi)
    m0, m1, tot = fibre_m(y)
    r1, r0 = np.max(m1 / (5 * y)), np.max((1 - m0) / (5 * y))
    terr = np.max(np.abs(tot - 1))
    s0, s1, _ = fibre_m(y, swap=True)
    rc = np.max(s1 / (5 * y))
    small = y < 0.01
    report('B', r1 <= 1 and r0 <= 1 and terr < 1e-9 and rc > 1,
           f"max m_1/(5y) = {r1:.3f}, max (1-m_0)/(5y) = {r0:.3f}; |total-1| <= {terr:.1e}; "
           f"CONTROL (F<->F*) max m_1/(5y) = {rc:.1f} (fires: {rc > 1}); "
           f"at y<0.01: max m_1/y = {np.max(m1[small] / y[small]):.2f}, max (1-m_0)/y = {np.max((1 - m0[small]) / y[small]):.2f}")


# ---------------------------------------------------------------- (C)
def O_odd(a, b):
    """parity of #T before the first S of the word V' with (1,1)M_V' = (a, b) (descent from the END of the word)."""
    tc = 0
    while not (a == 1 and b == 1):
        if b > a:
            b -= a; tc = 0
        elif a > 2 * b:
            k = (a - 1) // (2 * b)
            a -= 2 * b * k
        else:
            a, b = 2 * b - a, a - b; tc += 1
    return tc & 1


def brute(N):
    s_all = s_odd = 0.0
    for n in range(2, N + 1):
        w = n ** -3.0
        for a in range(1, n, 2):
            b = n - a
            if math.gcd(a, b) != 1: continue
            s_all += w
            if O_odd(a, b): s_odd += w
    return s_all, s_odd


def transfer(sign, Ks=(2000, 4000, 8000, 16000)):
    mp.mp.dps = 30
    z3 = mp.zeta(3)
    NP = 34
    xs = [mp.mpf(1) / 2 + mp.cos(mp.pi * (j + mp.mpf(1) / 2) / NP) / 2 for j in range(NP)]
    pv = [8 / (7 * z3) * mp.nsum(lambda j: mp.zeta(3, (2 * j + 1) * (1 + x)), [0, mp.inf]) for x in xs]
    pc = np.polynomial.chebyshev.chebfit(np.array([float(2 * x - 1) for x in xs]), np.array([float(v) for v in pv]), NP - 1)
    pif = lambda x: np.polynomial.chebyshev.chebval(2 * x - 1, pc)
    M, a, b = 40, 2 / 3, 1.0
    t = np.cos(np.pi * (np.arange(M) + 0.5) / M); rho = (a + b) / 2 + (b - a) / 2 * t
    wts = (-1) ** np.arange(M) * np.sin(np.pi * (np.arange(M) + 0.5) / M)

    def lag(xq):
        tq = (2 * xq - (a + b)) / (b - a)
        L = wts / (tq[:, None] - t[None, :])
        return L / L.sum(1, keepdims=True)

    vals = []
    for K in Ks:
        k = np.arange(K + 1)
        A = np.zeros((M, M)); f = np.zeros(M)
        for i, r0 in enumerate(rho):
            rk = r0 / (1 + 2 * k * r0); Jk = (1 + 2 * k * r0) ** -3.
            f[i] = (Jk * pif(rk)).sum()
            A[i] = ((Jk * (1 + 2 * rk) ** -3.)[:, None] * lag((1 + rk) / (1 + 2 * rk))).sum(0)
        dl = np.linalg.solve(np.eye(M) - sign * A, f)
        vals.append((lag(np.array([1.0 - 1e-13])) @ dl)[0])
    r1 = [(4 * vals[i + 1] - vals[i]) / 3 for i in range(len(vals) - 1)]
    r2 = [(8 * r1[i + 1] - r1[i]) / 7 for i in range(len(r1) - 1)]
    return r2[-1], abs(r2[-1] - r2[-2])


def check_C():
    bs = [brute(N) for N in (1000, 2000, 4000)]
    so = [x[1] for x in bs]
    d1, d2 = so[1] - so[0], so[2] - so[1]
    so_ext = so[2] + d2 * d2 / (d1 - d2)          # Aitken (tail ~ 1/N)
    G, gerr = transfer(+1)
    D, derr = transfer(-1)
    s_odd = (SIG_ALL - D) / 2
    cstar = (1 + 2 * s_odd) / 8
    ok = abs(G - SIG_ALL) < 1e-12 and abs(so_ext - s_odd) < 1e-7
    report('C', ok, f"CONTROL Σ_all = {G:.15f} vs exact {SIG_ALL:.15f} (|Δ| {abs(G - SIG_ALL):.1e}); "
           f"D = {D:.15f} (Richardson spread {derr:.0e}); Σ_odd transfer {s_odd:.13f} vs brute (extrap.) {so_ext:.10f}; "
           f"c* = {cstar:.13f} = c/2 + (1-2D)/16 = {C_TREE / 2 + (1 - 2 * D) / 16:.13f}; c*/c = {cstar / C_TREE:.6f}")
    return cstar


# ---------------------------------------------------------------- (D)
def words(NMAX):
    """all words V: (a, b, H, has_S, O-parity-so-far info, #T, last).  Generated by appending letters (forward order)."""
    out = []
    st = [(1, 1, 0, False, 0, '')]   # tpre = #T before the first S (frozen once S seen)
    while st:
        a, b, H, hasS, tpre, last = st.pop()
        out.append((a, b, H, hasS, tpre, last))
        for L in 'SRT':
            if L == 'S': na, nb, dH = a, a + b, 0
            elif L == 'R': na, nb, dH = a + 2 * b, b, 1
            else: na, nb, dH = a + 2 * b, a + b, 1
            if na + nb > NMAX: continue
            nt = tpre if hasS else tpre + (L == 'T')
            st.append((na, nb, H + dH, hasS or L == 'S', nt, L))
    return out


def check_D(cstar, ks=(10, 20, 40, 80, 160), NMAX=1500):
    W = [w for w in words(NMAX) if w[5] != 'R']
    yg = np.exp(np.linspace(math.log(1e-5), math.log(1e4), 60001)) * (1 + 1e-9 * math.pi)
    m0, m1, _ = fibre_m(yg)
    dy = np.gradient(yg)
    out = []
    for k in ks:
        Dk = 0.0
        for a, b, H, hasS, tpre, last in W:
            n = k + 1 - H
            nmin = 1 if last in ('', 'S') else 0
            if n < nmin: continue
            p, r = a + 2 * n * b, b
            if hasS:
                if tpre & 1: Dk += 1 / (4 * p * r * r)
            else:
                mm = m0 if (tpre & 1) == 0 else m1
                Dk += float(np.sum(mm * dy / (2 * (p * yg + r) ** 3)))
                if (tpre & 1) == 0:   # y < y0 = yg[0]: m_0 = 1 - O(y), m_1 = O(y) (fibre lemma); exact to O(y0^2)
                    Dk += 1 / (4 * p * r * r) - 1 / (4 * p * (p * yg[0] + r) ** 2)
        out.append(k * Dk)
    rising = all(out[i] < out[i + 1] for i in range(len(out) - 1)) and out[-1] < cstar
    report('D (soft)', rising, "k D*(k) = " + ", ".join(f"{k}: {v:.5f}" for k, v in zip(ks, out)) +
           f"  (c* = {cstar:.5f}; truncation a+b <= {NMAX})")


if __name__ == '__main__':
    check_A()
    check_B()
    cs = check_C()
    check_D(cs)
    print('ALL OK' if OK else 'SOME CHECK FAILED')
