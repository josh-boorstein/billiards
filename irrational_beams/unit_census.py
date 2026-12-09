"""[Deposit] Open problem 2 (Section 6), "Which units are finite?": every irrational root sigma in (0.05, 3.95) of a unit of Z[sigma] with
minimal polynomial of degree <= 3 and coefficients |c| <= 6, and its floating-point trace (`python unit_census.py 3 6 2`;
run_all.py --sweep). Paper: "Irrational right triangles with finitely many perpendicular beams". Research name:
probes/s976_unit_census.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under irrational_beams/) and
this paragraph. Run through run_all.py. Its pool uses the forkserver start method (the research script forks); record
data/s976_unit_census_D3_H6.json (research name kept).

s976 — UNIT census: which σ = 4cos²α that are units of ℤ[σ] give a FINITE L1 perpendicular-beam partition? Complete inside a box.

PRE-REGISTERED (s976, user: *do censuses start from units of ℤ[σ]?* → *yes*). Theorem I′ ([BEAM-INF-UNIT]): finite partition at irrational α
⇒ σ a unit of ℤ[σ] (primitive minimal polynomial with constant term ±1). So the units in a box (degree ≤ D, |coefficients| ≤ H) are a
SUPERSET of the finite points of that box — unlike the coincidence censuses (§s973 (2), probes/s976_census_ext.py), which are complete for
nothing. Enumerate every primitive integer polynomial of degree 2…D, lead > 0, constant term ±1, |c_i| ≤ H; every real root σ ∈ (0.05, 3.95);
keep it iff its MINIMAL polynomial (exact factor) has constant term ±1 and α/π ∉ ℚ (s973_exact_partition.arith: non-monic, or a conjugate
outside [0, 4] — Kronecker); dedupe by root. Float test exactly as the coincidence census (s973_coincidence_census.test: ε = 1e-6 screen,
then 1e-9; finite := no capped piece and equal branch count).
  (U1) CONTROL: the box D = 3, H = 6 contains α₂ (σ² − 2σ − 1), α₃ (σ³ − 4σ² + 3σ − 1), D₂ = ½ (2σ² − 6σ + 1), L12_a (σ³ − 5σ² + 5σ + 1);
       all four must test finite (else the instrument is wrong).
  (U2) finite points are SPARSE among irrational units (≤ 10 % of the box).
  (U3) every finite point is a known type — an F(m, J) point or a §s973/§s976 coincidence (any of T1–T5, K ≤ 20) — OR it is not: the count
       of finite points outside every coincidence type found so far is the census's answer.
Could come out otherwise: a control infinite (instrument), finite points dense among units (U2 fails), finite points of no known type.
PRIOR ART: §s972 (2) (five quadratic units screened: √2 − 1, 1/φ, φ infinite-looking; φ², 2 − √3 rational α); §s973 (2), §s976 (census
types); rulings/ledgers grep 'unit census' / 'units of ℤ[σ' / 'enumerate' → none (no unit-seeded census exists).
DATA: data/s973_coincidence_census_K20_certified_hardened.json, data/s976_census_ext_K20.json (known finite points, for U3); data_index →
none for a unit census.
Usage: nice python probes/s976_unit_census.py D H [NPROC] → data/s976_unit_census_D{D}_H{H}.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import itertools, json, math, os, sys, time
import multiprocessing
import numpy as np
import sympy as sp
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
D, H = int(sys.argv[1]), int(sys.argv[2])
NPROC = int(sys.argv[3]) if len(sys.argv) > 3 else 2
OUT = 'data/s976_unit_census_D%d_H%d.json' % (D, H)
S = sp.Symbol('S')


def candidates():
    import exact_partition as X
    keep = {}
    for d in range(2, D + 1):
        for lead in range(1, H + 1):
            for mid in itertools.product(range(-H, H + 1), repeat=d - 1):
                for c0 in (1, -1):
                    co = [lead, *mid, c0]
                    if math.gcd(*co) != 1:
                        continue
                    rts = [r.real for r in np.roots(co) if abs(r.imag) < 1e-9 and 0.05 < r.real < 3.95]
                    if not rts:
                        continue
                    for fac, _ in sp.factor_list(sum(sp.Integer(c) * S ** (len(co) - 1 - i) for i, c in enumerate(co)), S)[1]:
                        fp = sp.Poly(fac, S); fc = [int(c) for c in fp.all_coeffs()]
                        if fp.degree() < 1 or abs(fc[-1]) != 1:
                            continue
                        if fc[0] < 0:
                            fc = [-c for c in fc]
                        for r in rts:
                            if abs(float(fp.eval(r))) < 1e-7 * max(1, max(abs(c) for c in fc)):
                                key = round(r, 10)
                                if key in keep:
                                    continue
                                ar = X.arith(fc, r)
                                if ar['irrational']:
                                    keep[key] = (r, fc)
    return sorted(keep.values())


def test(item):
    import coincidence_census as C0
    sig, co = item
    a = math.acos(math.sqrt(sig) / 2)
    row = C0.test((a, ['unit:' + ','.join(map(str, co))]))
    row['minpoly'] = co; row['sigma1'] = sig
    return row


if __name__ == '__main__':
    t0 = time.time()
    C = candidates()
    print(f'{len(C)} irrational unit roots σ in the box D={D} H={H} ({time.time() - t0:.0f}s)', flush=True)
    rows = []
    with multiprocessing.get_context('forkserver').Pool(NPROC) as P:
        for i, r in enumerate(P.imap(test, C, chunksize=4)):
            rows.append(r)
            if i % 200 == 0 or r['finite']:
                json.dump(dict(D=D, H=H, n=len(C), done=len(rows), rows=rows), open(OUT, 'w'), default=str)
                print(f'{len(rows)}/{len(C)} {time.time() - t0:.0f}s finite {sum(x["finite"] for x in rows)}', flush=True)
    json.dump(dict(D=D, H=H, n=len(C), done=len(rows), rows=rows), open(OUT, 'w'), default=str)
    fin = [r for r in rows if r['finite']]
    print(f'DONE {len(fin)} finite of {len(rows)} ({time.time() - t0:.0f}s)')
    for r in sorted(fin, key=lambda r: r['x']):
        print(f"  x={r['x']:.10f} σ={r['sigma1']:.10f} n={r['n9']} minpoly={r['minpoly']}")
