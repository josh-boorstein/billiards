"""[Deposit] *Check* of Lemma 4.4 and the proof of Theorem A(ST): the identities of the mirror (a) and of (b), (c), and at 1060 window roots (j
<= 40) the unimodality (d) and every fan constraint at both ends of its interval. Paper: "Irrational right triangles with finitely
many perpendicular beams". Research name: probes/s1083_st_unimodal.py, copied verbatim except imports (deposit names), paths
(data/ and figs/ under irrational_beams/) and this paragraph. Run through run_all.py.

s1083 — THEOREM A(ST) FOR EVERY m ≥ j + 1 by UNIMODALITY of the formal η-sequence (ledger general_triangles.md §s1083 (6)). Checks of the
proof's identities and inequalities; not the proof.
  (I1) mirror: Σ_{2m−ν} = Σ_ν, M_{2m+1−ν} = M_ν, cos ψ_{2m+1−ν} = −cos ψ_ν (formal descent, ψ_{2k} = 2kα, ψ_{2k+1} = ε + 2kα, ε = π − 2mα);
  (I2) f(k) := 2cos ψ_{2k+1} − η_k − η_{k+1} = −2η_{m−k};  M_{2k} = (η_{m−k} + η_{m−k+1})/2;  M_{2k} − cos ψ_{2k} = η_{m−k} + η_{m−k+1} − η_k;
  (I3) η_m = cot α sin ε − cos ε;  (I4) η_{k−1} − η_k = (2/sin α)|1 − c e^{−iδ′}| sin((2k−1)α + φ), δ′ = α − ε, φ = arg(1 − c e^{−iδ′});
  (R) at every window root, j ≤ 40, j+1 ≤ m ≤ 2j + 6: η strictly decreasing on [0, j], η_l < 0 on (j, m], and EVERY constraint of every fan
      F_i (formal centre h_i = 2i − 1, folded to 2m+1−h_i when h_i > m) checked DIRECTLY by the descent's affine forms at both ends of its own
      interval I_i = (η_i, η_{i−1}) — offsets |t_ν| ≤ 1, signs p_{ν−1} ≥ 0, cos ψ_ν > 0, for ν ≤ its centre — with the tight ones listed;
      and the only interior offset zero of each fan is its centre (n = 2j). Also: no root at m = j (η_j = η_m < 0 on the window).
Not PRE-REGISTERED (a proof's keeper). PRIOR ART: §s1083 (2), (5); §s979 (2); note Thm A(ST) proof (sinusoid lemma, M_{2k}). DATA: none.
Usage: python probes/s1083_st_unimodal.py
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import random
from mpmath import mp, mpf, sin, cos, pi, cot, arg, mpc, exp, fabs
mp.dps = 40
R = random.Random(10836)


def psi(nu, a, m):
    e = pi - 2 * m * a
    return 2 * (nu // 2) * a if nu % 2 == 0 else e + 2 * (nu // 2) * a


_CACHE = {}


def Sig(nu, a, m):
    key = (a, m)
    if key not in _CACHE:                                            # prefix sums over l ≤ 2m, once per (α, m)
        if len(_CACHE) > 64: _CACHE.clear()
        acc, pre = mpf(0), [mpf(0)]
        for l in range(1, 2 * m + 1):
            acc += (-1) ** (l + 1) * sin(psi(l, a, m)); pre.append(2 * cot(a) * acc)
        _CACHE[key] = pre
    return _CACHE[key][nu]


def M(nu, a, m): return (Sig(nu, a, m) + Sig(nu - 1, a, m)) / 2
def eta(k, a, m): return M(2 * k, a, m) + cos(psi(2 * k, a, m)) if k > 0 else mpf(1)


def identities():
    w = {}
    for _ in range(150):
        m = R.randint(3, 25); a = pi / (2 * m + 1) + (pi / (2 * m) - pi / (2 * m + 1)) * mpf(R.random()); e = pi - 2 * m * a; c = cos(a)
        nu = R.randint(1, 2 * m - 1); k = R.randint(1, m - 1)
        w['I1'] = max(w.get('I1', 0), fabs(Sig(2 * m - nu, a, m) - Sig(nu, a, m)), fabs(M(2 * m + 1 - nu, a, m) - M(nu, a, m)) if nu >= 1 else 0,
                      fabs(cos(psi(2 * m + 1 - nu, a, m)) + cos(psi(nu, a, m))))
        f = 2 * cos(psi(2 * k + 1, a, m)) - eta(k, a, m) - eta(k + 1, a, m)
        w['I2'] = max(w.get('I2', 0), fabs(f + 2 * eta(m - k, a, m)), fabs(M(2 * k, a, m) - (eta(m - k, a, m) + eta(m - k + 1, a, m)) / 2),
                      fabs(M(2 * k, a, m) - cos(psi(2 * k, a, m)) - (eta(m - k, a, m) + eta(m - k + 1, a, m) - eta(k, a, m))))
        w['I3'] = max(w.get('I3', 0), fabs(eta(m, a, m) - (cot(a) * sin(e) - cos(e))))
        z = 1 - c * exp(mpc(0, -(a - e))); kk = R.randint(1, m)
        w['I4'] = max(w.get('I4', 0), fabs(eta(kk - 1, a, m) - eta(kk, a, m) - 2 / sin(a) * abs(z) * sin((2 * kk - 1) * a + arg(z))))
        assert 0 < arg(z) < pi / 2
    for k_, v in w.items():
        print(f'identity {k_}: max residual {float(v):.1e}'); assert v < mpf(10) ** -35


def root(j, m):
    lo, hi = pi / (2 * m + 1), pi / (2 * m)
    if not (eta(j, lo, m) > 0 > eta(j, hi, m)): return None
    a0, a1 = lo, hi
    for _ in range(170):
        mid = (a0 + a1) / 2
        if eta(j, mid, m) > 0: a0 = mid
        else: a1 = mid
    return (a0 + a1) / 2


def check_root(j, m, a):
    e = pi - 2 * m * a; tol = mpf(10) ** -30
    et = [eta(k, a, m) for k in range(0, m + 1)]
    assert all(et[k - 1] > et[k] for k in range(1, j + 1)) and abs(et[j]) < tol and all(et[l] < 0 for l in range(j + 1, m + 1))
    tight = 0
    for i in range(1, j + 1):
        h = 2 * i - 1; cen = h if h <= m else 2 * m + 1 - h
        lo, hi = et[i], et[i - 1]
        for nu in range(1, cen + 1):
            Mn = M(nu, a, m); cp = cos(psi(nu, a, m)); assert cp > 0
            for s in (lo, hi):
                t = (-1) ** nu * (s - Mn) / cp
                pprev = (-1) ** (nu - 1) * (s - Sig(nu - 1, a, m))       # p_{ν−1}; steps all positive on the descent
                assert abs(t) <= 1 + tol and pprev >= -tol, (j, m, i, nu, float(t), float(pprev))
                tight += (abs(abs(t) - 1) < tol) + (abs(pprev) < tol)
            if nu < cen:                                             # interior zero of t_ν must lie outside I_i
                assert not (lo + tol < Mn < hi - tol), ('zero inside', j, m, i, nu)
        assert lo - tol < M(cen, a, m) < hi + tol                    # the centre
    return tight


def main():
    identities()
    n = 0; tights = 0
    for j in range(1, 41):
        if j >= 2:                                                   # m = j: η_j = η_m = cot α sin ε − cos ε < 0 inside the window
            lo, hi = pi / (2 * j + 1), pi / (2 * j)
            assert all(eta(j, lo + (hi - lo) * t, j) < 0 for t in (mpf('1e-9'), mpf('0.01'), mpf('0.5'), mpf('0.999')))
        for m in range(max(2, j + 1), 2 * j + 7):
            a = root(j, m); assert a is not None, (j, m)
            tights += check_root(j, m, a); n += 1
    print(f'(R) {n} roots (j <= 40, j+1 <= m <= 2j+6): eta unimodal as claimed, every fan constraint holds at both ends of its interval, '
          f'no interior offset zero but the centre; {tights} tight end-constraints (junctions); no root at m = j (j = 2..40)')


if __name__ == '__main__':
    main()
