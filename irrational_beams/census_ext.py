"""[Deposit] Section 5, the second search, relation types h_v + h_w = 0 and h_v - h_w = +-1 (with coincidence_census.py, which searches h_v =
1/2, h_v + h_w = 1, h_v = h_w); run_all.py --sweep only. Paper: "Irrational right triangles with finitely many perpendicular
beams". Research name: probes/s976_census_ext.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under
irrational_beams/) and this paragraph. Run through run_all.py. Its pool uses the forkserver start method (the research script
forks).

s976 — §s973 (2)'s first-leg coincidence census EXTENDED by two relation types it did not search (queue s974-g / §s976 (1)):
   (T4) h_v + h_w = 0 (v ≠ w)   — the odd-J type of F(m, J): h(R_k) + h(A_{m−1}) = 0, k = (m/2)(2J+1);
   (T5) h_v − h_w = ±1 (v ≠ w).
Same vertices, window, rational drop (denominator ≤ 400) and finiteness test as probes/s973_coincidence_census.py (imported); only
roots NOT already among the K-census candidates (data/s973_coincidence_census_K{K}.json, key round(α, 11)) are traced.
PRE-REGISTERED (s976): (E1) CONTROL — T4 recovers the odd-J points F(m, J), m even, (2J+1)m/2 ≤ K (m = 2: J = 1 … 9 ⇒ k ≤ 19;
J = 1 is α_n, already a T1 root, so deduped); (E2) the finite set among the new roots is NOT exhausted by F(m, J) (a new family) —
or it is (then the paper's census is 'F(m, J) ⊕ the §s973 list'); (E3) every finite point is a unit (Theorem I′; else instrument bug),
and none lies in (π/4, π/3) except where §s973 (3) already certified two.
Could come out otherwise: T4 finds no odd-J point (the float test of §s976 (1) would be wrong), or finds non-units (instrument).
PRIOR ART: §s973 (2) (types T1–T3 only), §s976 (1) (odd J measured); rulings --grep 'census' → none beyond §s973.
DATA: data/s973_coincidence_census_K20.json (dedupe base, 9 865 candidates).
Usage: nice python probes/s976_census_ext.py [K] [NPROC]  → data/s976_census_ext_K{K}.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import json, math, os, sys, time
from fractions import Fraction
import multiprocessing
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
sys.argv += [] 
K = int(sys.argv[1]) if len(sys.argv) > 1 else 20
NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else 2
import coincidence_census as C0
OUT = 'data/s976_census_ext_K%d.json' % K


def candidates(K):
    V = C0.verts(K)
    old = {round(r['alpha'], 11) for r in json.load(open('data/s973_coincidence_census_K%d.json' % K))['rows']}
    C = []
    for i, (n1, h1) in enumerate(V):
        for n2, h2 in V[i + 1:]:
            for a in C0.roots(lambda a: h1(a) + h2(a)):
                C.append((a, 'T4', n1, n2))
            for s in (1, -1):
                for a in C0.roots(lambda a: h1(a) - h2(a) - s):
                    C.append((a, 'T5%+d' % s, n1, n2))
    keep = {}
    for a, t, n1, n2 in C:
        x = 2 * a / math.pi
        fr = Fraction(x).limit_denominator(400)
        if abs(float(fr) - x) < 1e-12 or round(a, 11) in old:
            continue
        keep.setdefault(round(a, 11), (a, []))[1].append('%s:%s=%s' % (t, n1, n2))
    return sorted(keep.values())


if __name__ == '__main__':
    t0 = time.time()
    Cs = candidates(K)
    print(f'{len(Cs)} NEW candidate roots (K = {K}), {time.time() - t0:.0f}s', flush=True)
    if '--count' in sys.argv:
        sys.exit()
    rows = []
    with multiprocessing.get_context('forkserver').Pool(NPROC) as P:
        for i, row in enumerate(P.imap(C0.test, Cs, chunksize=8)):
            rows.append(row)
            if i % 200 == 0 or row['finite']:
                json.dump(dict(K=K, n_candidates=len(Cs), done=len(rows), rows=rows), open(OUT, 'w'), indent=0)
                print(f'{len(rows)}/{len(Cs)} {time.time() - t0:.0f}s finite so far {sum(r["finite"] for r in rows)}', flush=True)
    json.dump(dict(K=K, n_candidates=len(Cs), done=len(rows), rows=rows), open(OUT, 'w'), indent=0)
    fin = [r for r in rows if r['finite']]
    print(f'DONE {len(fin)} finite of {len(rows)}; {time.time() - t0:.0f}s')
    for r in fin:
        print(f"  x={r['x']:.10f} σ1={r['sigma1']:.10f} n={r['n9']} tags={r['tags'][:3]}")
