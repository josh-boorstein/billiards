"""[Deposit] Remark 4.6: the numerical threshold predicted by the second-order terms alone (POST HOC; not part of any proof), at the 49 census points of lift_threshold.py. Paper: "Non-degenerate finite points of a limit map lift to irrational right triangles with finitely many perpendicular beams" (in preparation). Research name: probes/s1012_lift_predict.py, copied verbatim except imports (deposit names), paths (data/ under irrational_beams/) and this paragraph. Run through run_all.py.

s1012 — `s1008-a` half 1b, POST HOC (designed after seeing `probes/s1012_lift_threshold.py census`; not pre-registered):
the SECOND-ORDER threshold predictor. Every constraint at every cell end, along the gluing curve, has value v(α) = η + cα² + O(α⁴)
(fitted exactly from three panels m = 4000, 8000, 16000 at 50 digits); a strict constraint (η > 0) with c < 0 fails near α = √(η/|c|),
i.e. m* = π/(2√(η/|c|)) − e*/2; prediction M_pred = max(1 − min δ, ⌈max m*⌉), compared with the measured M_true.
Input data/scratch/s1012/lift_threshold_census.json → data/scratch/s1012/threshold_predict.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json
from fractions import Fraction as Fr
import mpmath as mp
import lift_threshold as T, lift_check as L
from lift_shapes import shape_of
mp.mp.dps = 50
rows = [r for r in json.load(open('data/lift_threshold_census.json')) if 'skipped' not in r]
out = []
def ends_at(shape, gf, l1, l2, m, estar, labs):
    e = T.glue_e(shape, gf, l1, l2, m, estar); a = mp.pi / (2 * m + e)
    vals = []
    for i, tok in enumerate(shape):
        c = T.fan_cons(L.expand(tok), e, a)
        d = {l: (cs, c0) for cs, c0, l in c}
        lo = mp.mpf(0) if labs[i][0] is None else -d[labs[i][0]][1] / d[labs[i][0]][0]
        hi = mp.mpf(1) if labs[i][1] is None else -d[labs[i][1]][1] / d[labs[i][1]][0]
        for l, (cs, c0) in d.items():
            vals.append(((i, 'lo', l), cs * lo + c0)); vals.append(((i, 'hi', l), cs * hi + c0))
        vals.append(((i, 'width', ''), hi - lo))
    return a, dict(vals)
for r in rows:
    G = Fr(r['G']); e = 2 * G; estar = mp.mpf(e.numerator) / e.denominator
    opened, fans, shape = shape_of(G)
    gf, l1, l2 = T.designated(r['G'], shape, e)
    chk = L.check(r['G'], shape, e)
    labs = []
    for i, en in enumerate(chk['ends']):
        lo_l = [l for l in en['tight_lo'] if l not in ('p0>0',)] if Fr(en['lo']) != 0 else []
        hi_l = [l for l in en['tight_hi'] if l != 's<1'] if Fr(en['hi']) != 1 else []
        labs.append((lo_l[0] if lo_l else None, hi_l[0] if hi_l else None))
    a1, v1 = ends_at(shape, gf, l1, l2, 4000, estar, labs)
    a2, v2 = ends_at(shape, gf, l1, l2, 8000, estar, labs)
    preds = []
    for k in v1:
        # v = η + c a² + d a⁴: two points → eliminate d approximately (Richardson on a² ratio)
        x1, x2 = a1 ** 2, a2 ** 2
        c = (v1[k] * x2 ** 2 - v2[k] * x1 ** 2) / (x1 * x2 * (x2 - x1)) * -1 if False else None
        # solve η + c x + d x² exactly from 3 points instead
        preds.append(k)
    a3, v3 = ends_at(shape, gf, l1, l2, 16000, estar, labs)
    best = (0, None)
    for k in v1:
        X = [a1 ** 2, a2 ** 2, a3 ** 2]; V = [v1[k], v2[k], v3[k]]
        M = mp.matrix([[1, x, x * x] for x in X]); sol = mp.lu_solve(M, mp.matrix(V))
        eta, c = sol[0], sol[1]
        if eta > mp.mpf(10) ** -20 and c < 0:
            af = mp.sqrt(eta / -c); mp_ = mp.pi / (2 * af) - estar / 2
            if mp_ > best[0]: best = (float(mp_), (k, float(eta), float(c)))
    Mpred = max(r['m_first'], int(mp.ceil(best[0])) if best[1] else 0)
    out.append(dict(src=r['src'], G=r['G'], m_first=r['m_first'], M_true=r['M_true'], m_pred=best[0], M_pred=Mpred, binding=best[1]))
    print(f"{r['src']:5s} {r['G']:8s} first={r['m_first']:3d} M_true={r['M_true']:3d} M_pred={Mpred:3d} (m*={best[0]:.2f}) {best[1]}", flush=True)
json.dump(out, open('data/threshold_predict.json', 'w'), indent=1, default=str)
print('match', sum(o['M_true'] == o['M_pred'] for o in out), '/', len(out))
