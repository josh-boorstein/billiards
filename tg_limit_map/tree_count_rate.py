"""[Deposit] Remark 5.7 (the rate, a measurement): the relative error r of N_A against (4/pi^2) L log L at 400 uniformly distributed theta, L =
50, 200, 800, 3200; control: the normalisation 12/pi^2. Paper: "The limit map of perpendicular beams in right triangles IV: the
staying cells, generated and counted by one Farey tree" (IV, in preparation). Research name: probes/s1160_tg_count_rate.py, copied
verbatim except the output path (data/ under tg_limit_map/), the import of _setup and this paragraph. Run through run_tree.py.

s1160 — `s1159-a` item 3 (rate), FIRST LOOK: is T_G IV Prop 2.12(i)'s relative error of order 1/log L in measure?

PRE-REGISTERED (written before the run).
Instrument: [TG-ODD-RUN] (general_triangles.md §s1160): N_A(eps) = sum_k c_k [2 ||q_k theta|| > eps] EXACTLY, so N_A is read off
theta's CF digits (exact integers), no walk. theta = U / 2^B, U uniform (B bits, B = 3.2 L + 200 so q_k up to e^{L} is exact).
Rel(L) := N_A(e^{-L}) / ((4/pi^2) L ln L) - 1, at L in {50, 200, 800, 3200}, 400 theta each (same theta for all L).
Predictions (Rem 2.13's expectation): (R1) the median of |Rel| falls by a factor in [1.4, 3.5] from L = 50 to L = 3200
(ln 3200 / ln 50 = 2.06; a power law L^{-1/4} or faster would give >= 2.8, L^{-1/2} gives 8); (R2) the IQR of Rel * ln L does
not grow by more than 1.5x from L = 200 to 3200 (tight at scale 1/ln L); (R3) median Rel * ln L reported (the bias constant, no
prediction). Could it have come out otherwise? Yes: (R1) fails for any power-law rate L^{-a}, a >= 0.3, and for no decay.
CONTROL (must FIRE): the same statistic with the WRONG normalization (12/pi^2) L ln L (Haynes's all-edge constant) has median
|Rel| that does NOT fall (stays near 2) — (R1) fails on it.
PRIOR ART: T_G IV Rem 2.13 (the 1/log L expectation, from AD01 stable-1 fluctuations, not measured); general_triangles.md §s1071
(2) (the printed proof gives no rate); §s1159b (3) (N_A/(L log L) median 0.42 at L = 1400 — one point, no rate); rulings.py --grep
"rate" "1/log" -> none for TG-COUNT.
DATA: data_index.py --grep tg_count -> data/s1159_tg_third_share.json (one L only). Output: data/s1160_tg_count_rate.json.
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import json
import math
import random
import statistics as st


def cf_digits(num, den, maxn):
    out = []
    while den and len(out) < maxn:
        a, r = divmod(num, den)
        out.append(a)
        num, den = den, r
    return out


def n_a_curve(U, B, Ls):
    """N_A(e^{-L}) for each L, via c_k [2 beta_k > eps], beta_k = 1/(q_{k+1} + q_k x_{k+2})."""
    d = cf_digits(U, 1 << B, 10 ** 7)  # d[0] = 0 (theta in (0,1)), digits a_1.. = d[1:]
    a = d[1:]
    qm, q = 0, 1
    res = {L: 0 for L in Ls}
    Lmax = max(Ls)
    for k in range(len(a) - 2):
        qn = a[k] * q + qm  # q_{k+1}
        if math.log(qn) > Lmax + 5:
            break
        if q % 2 == 1:
            c = (a[k] + 1) // 2 if qm % 2 == 1 else a[k] // 2
            if c:
                x = 1.0 / (a[k + 1] + 1.0 / (a[k + 2] + 0.5))  # x_{k+2}, enough for the threshold test
                lb = -(math.log(qn) + math.log1p((q / qn) * x)) + math.log(2)  # log(2 beta_k)
                for L in Ls:
                    if lb > -L:
                        res[L] += c
        qm, q = q, qn
    return res


def main():
    Ls = [50, 200, 800, 3200]
    rng = random.Random(11601)
    B = int(3.2 * max(Ls)) + 200
    rows = []
    for _ in range(400):
        U = rng.getrandbits(B) | 1
        rows.append(n_a_curve(U, B, Ls))
    out = {"n_theta": 400, "B": B, "by_L": {}}
    for norm_name, cst in (("4/pi^2", 4 / math.pi ** 2), ("12/pi^2 (control)", 12 / math.pi ** 2)):
        stats = {}
        for L in Ls:
            rel = [r[L] / (cst * L * math.log(L)) - 1 for r in rows]
            sc = sorted(x * math.log(L) for x in rel)
            stats[L] = dict(med_abs_rel=st.median(abs(x) for x in rel), med_rel=st.median(rel),
                            med_rel_lnL=st.median(sc), iqr_rel_lnL=sc[300] - sc[100])
        out["by_L"][norm_name] = stats
    s = out["by_L"]["4/pi^2"]
    f = s[50]["med_abs_rel"] / s[3200]["med_abs_rel"]
    g = s[3200]["iqr_rel_lnL"] / s[200]["iqr_rel_lnL"]
    c = out["by_L"]["12/pi^2 (control)"]
    fc = c[50]["med_abs_rel"] / c[3200]["med_abs_rel"]
    out.update(R1_factor=f, R1=1.4 <= f <= 3.5, R2_iqr_growth=g, R2=g <= 1.5, control_factor=fc,
               CONTROL_FIRES=not (1.4 <= fc <= 3.5))
    json.dump(out, open("data/tree_count_rate.json", "w"), indent=1)
    for k, v in out["by_L"]["4/pi^2"].items():
        print(k, {a: round(b, 4) for a, b in v.items()})
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in out.items() if k != "by_L"})


if __name__ == "__main__":
    main()
