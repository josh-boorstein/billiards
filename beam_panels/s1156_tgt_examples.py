"""[Deposit] TGT, Section 10 (Examples 10.1-10.4, Tables 2-5), Section 11 items 1-2, and item (1) of *What is not proved* in Section
1 (five of the nine cells at m = 9). Run by run_tgt.py. Paper: TGT = "Perpendicular beams in right triangles: above G = 1/4, every
staying cell of the limit map has a closed-form region in each panel, non-empty exactly from a threshold panel on" (in
preparation).
Research name: probes/s1156_tgt_examples.py, copied verbatim except the import of _setup (also in place of its research sys.path
line, if any) and this paragraph.

s1156 — the worked examples of the transfer paper `tex/tgt/tgt.tex` §11 (Examples 11.1–11.4, Tables 1–4) and the billiard
checks quoted in its Computations section. KEEPER of the s1149 scratch (data/scratch/s1149/{examples,exact_window,partner_window,
edge_check}.py) and the s1156 scratch (data/scratch/s1156/{spineA,candA,limits,b3lim}.py); not a hypothesis test, so no
pre-registration — every number printed in §11 is produced here, and nothing here enters a proof.

  Table 1 (Example 11.1): the staying cells at (m, e) = (9, √5 − 1) and (6, 1.7) — the billiard partition (`s1134_panel_coverage
           .census`: exact interval propagation of the unfolding, words read at cell midpoints, no closed form), the spine of
           Definition 8.1 (budget ⌊(m − 2)/2⌋), the candidate list of Theorem 8.2 and each candidate's exact cell (Theorem 5.2,
           `s1132_tree_cell.cell`); check: live candidates = billiard tree cells, ends to 1e−8.
  Table 2 (Example 11.2): e-windows of tree words above ½ (Theorem 5.2 by bisection on a 4000-point e-grid), edge type core/cut
           (Corollary 5.4), the limit window (m = 10⁵, recognised as a rational with denominator ≤ 60), m²·(edge − limit).
  Table 3 (Example 11.3): the same for partner cells C(p) (Theorem 6.3, `s1132_partner_iet.partner_slice`).
  Table 4 (Example 11.4): the class point G* = 17/44 — e_m (the gluing root, `s1141_lift_margins.gluing`) and the billiard
           partition at (m, e_m); the limit ends 1/11, 6/11.
  Checks: billiard edge flips at e ± 3·10⁻⁵ (11 tree edges, 9 partner edges); the below-threshold RR interval at (m, e) = (5, 1.07).

Usage: probes/s1156_tgt_examples.py   → data/s1156_tgt_examples.json   (~2.5 min, mostly the m = 10⁵ limit windows)
"""
import _setup  # noqa: F401,E402  (deposit: this directory on the path, cwd = beam_panels/)
import resource; resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3,) * 2)
import sys, os, math, json, io, contextlib
from fractions import Fraction
import _setup  # noqa: F401,E402  (deposit: replaces the research sys.path line)
from s1132_tree_cell import cell
from s1132_partner_iet import partner_slice
from s1129_tree_threshold import tokword, h_top
from s1131_tree_thresh_proof import kappa0
from s1134_panel_coverage import census
from s1141_lift_margins import gluing

OUT = 'data/s1156_tgt_examples.json'
H = lambda w: sum(c in 'RT' for c in w)
U = lambda x, al: math.sin(x * al) / math.sin(al)


def spine(e, m):
    """Definition 8.1 at the panel above 1/2 (budget floor((m - 2)/2)); returns the word, the stage ratios and the stop reason."""
    al = math.pi / (2 * m + e); lam = 2 * math.cos(al); rho = lambda x: math.sin((x + 1) * al) / math.sin(x * al)
    Hm = (m - 2) // 2; k = kappa0(e, m); h = 0; W = ''; st = [k]
    while True:
        if k < lam:
            if h + 1 > Hm: stop = 'budget'; break
            W += 'R'; k = 1 / (lam - k); h += 1
        elif h <= Hm - 1 and k - lam < 1 / rho(Hm - h): W += 'T'; k = 1 / (k - lam); h += 1
        elif k - lam > rho(Hm - h + 1): W += 'S'; k -= lam
        else: stop = 'gap' if h <= Hm - 1 else 'budget'; break
        st.append(k)
    return W, st, stop, lam, Hm


def candidates(e, m):
    """Theorem 8.2's list: spine prefixes and P.L.R^j (P a prefix ending at a stage with rho > lambda, L off-spine), H <= Hmax."""
    W, st, stop, lam, Hm = spine(e, m); C = {W[:i] for i in range(len(W) + 1)}
    for i in range(len(W) + 1):
        if st[i] <= lam: continue
        for L in 'ST':
            if i < len(W) and W[i] == L: continue
            C |= {W[:i] + L + 'R' * j for j in range(Hm + 1)}
    return sorted((w for w in C if H(w) <= Hm), key=lambda w: (len(w), w)), W, st, stop, lam, Hm


def table1():
    out = []
    for m, e in [(9, math.sqrt(5) - 1), (6, 1.7)]:
        al = math.pi / (2 * m + e); B0 = U(e + 1, al); stay = U(e - 1, al)
        rows = [r for r in census(e / 2, m)['rows'] if r['lo'] >= stay - 1e-12]
        C, W, st, stop, lam, Hm = candidates(e, m); cand = {}
        for w in C:
            lo, hi, *_ = cell(w, e, m); cand[w] = (B0 - hi, B0 - lo) if hi > lo else None
        live = {w: v for w, v in cand.items() if v}
        bil = {r['addr']: (r['lo'], r['hi']) for r in rows if r['fam'] == 'T:tree'}
        ok = set(live) == set(bil) and all(max(abs(live[w][0] - bil[w][0]), abs(live[w][1] - bil[w][1])) < 1e-8 for w in live)
        out.append(dict(m=m, e=e, stay=stay, lam=lam, Hmax=Hm, spine=W, ratios=st, stop=stop, candidates=cand, agree=ok,
                        cells=[dict(lo=r['lo'], hi=r['hi'], hits=r['nf'], fam=r['fam'], word=r['addr']) for r in rows]))
        print(f"Table 1  m={m} e={e:.6f}: staying part ({stay:.6f}, 1), {len(rows)} cells (A3: {m}); spine {W!r} stop={stop} "
              f"ratios {[round(x, 4) for x in st]} lam={lam:.4f}; {len(C)} candidates, {len(live)} live; closed form = billiard: {ok}")
        for r in rows:
            print(f"    ({r['lo']:.6f}, {r['hi']:.6f})  hits {r['nf']:>4}  {r['fam']:<8} {r['addr'] if r['addr'] is not None else ''}")
        nt = sum(r['hi'] - r['lo'] for r in rows if r['fam'] != 'T:tree')
        print(f"    non-tree length {nt:.6f} = {nt / (1 - stay):.4f} of the staying part")
    return out


def edges(width, a, b, N=4000):
    es = [a + (b - a) * (k + 0.5) / N for k in range(N)]; al = [width(e) > 1e-15 for e in es]; out = []
    for i in range(N - 1):
        if al[i] != al[i + 1]:
            x, y = es[i], es[i + 1]
            for _ in range(60):
                c = (x + y) / 2; (x, y) = (c, y) if (width(c) > 1e-15) == al[i] else (x, c)
            out.append(((x + y) / 2, 'up' if not al[i] else 'down'))
    return out, al[0], al[-1]


def tree_width(W, m):
    def f(e):
        lo, hi, c, core, ov = cell(W, e, m); return hi - lo
    return f


def edge_kind(W, m, e0, d):
    e = e0 + (1e-9 if d == 'up' else -1e-9); lo, hi, c, core, ov = cell(W, e, m)
    return 'core' if abs(core - (hi - lo)) < 1e-12 else 'cut'


def partner_width(p, m):
    t = tokword(p); h = h_top(t)
    def f(e):
        lo, hi, _ = partner_slice(t, e, m, h); return hi - lo
    return f


def window_table(words, wfun, a, b, first, kind=None):
    res = {}
    for W in words:
        h = H(W); ms = (first(h), first(h) + 1, first(h) + 4, 40, 200)
        big = [x for x, _ in edges(wfun(W, 100000), a, b)[0]]
        lim = [str(Fraction(x).limit_denominator(60)) for x in big]
        rows = {}
        for m in ms:
            ed, lo_alive, hi_alive = edges(wfun(W, m), a, b)
            rows[m] = [dict(e=x, dir=d, kind=(kind(W, m, x, d) if kind else None),
                            m2gap=(m * m * (x - big[i]) if len(ed) == len(big) else None)) for i, (x, d) in enumerate(ed)]
            rows[m] = dict(edges=rows[m], alive_at_a=lo_alive, alive_at_b=hi_alive)
        res[W] = dict(H=h, limit=big, limit_q=lim, rows=rows)
        print(f"  {W or '()':7} H={h} limit {lim}: " + "  ".join(
            f"m={m}: " + ",".join(f"{x['e']:.6f}{'*' if x['kind'] == 'cut' else ''}" for x in r['edges']) +
            ("" if r['alive_at_a'] is False and r['alive_at_b'] is False else f"[{'a' if r['alive_at_a'] else ''}{'b' if r['alive_at_b'] else ''}]")
            for m, r in rows.items()))
        print("          m^2 gap: " + "  ".join(f"m={m}: " + ",".join('%+.2f' % x['m2gap'] for x in r['edges'] if x['m2gap'] is not None)
                                         for m, r in rows.items()))
    return res


def table4():
    G = Fraction(17, 44); m0, ge = gluing(G); out = []
    print(f"Table 4  G*={G}: gluing from m0={m0}; limit ends 1/11 = {1/11:.6f}, 6/11 = {6/11:.6f}")
    for m in (7, 8, 11, 40, 80):
        e = ge(m); rows = census(e / 2, m)['rows']
        out.append(dict(m=m, e=e, cells=[dict(lo=r['lo'], hi=r['hi'], hits=r['nf'], fam=r['fam'], word=r['addr']) for r in rows]))
        print(f"    m={m:3} e_m={e:.6f} m^2(e_m-2G*)={m*m*(e-float(2*G)):+.3f}  " +
              "  ".join(f"{r['addr'] if r['fam'] == 'P:tree' else r['fam']}:({r['lo']:.6f},{r['hi']:.6f}) {r['nf']}h" for r in rows))
    return out


def checks():
    out = {}
    tree = [('RT', 6, 'up'), ('RT', 6, 'down'), ('TT', 6, 'up'), ('TT', 6, 'down'), ('RTR', 8, 'up'), ('RTR', 8, 'down'),
            ('SSRSSR', 6, 'up'), ('SSRSSR', 6, 'down'), ('RSRS', 6, 'up'), ('RSRS', 6, 'down'), ('RR', 6, 'down')]
    part = [('T', 9, 'up'), ('T', 9, 'down'), ('RT', 8, 'up'), ('RT', 8, 'down'), ('TR', 8, 'up'), ('TR', 8, 'down'), ('R', 9, 'up'),
            ('RTT', 10, 'up'), ('RTT', 10, 'down')]
    for label, cases, wf, a, b, fam in [('tree', tree, tree_width, 1, 2, 'T:tree'), ('partner', part, partner_width, 0.5, 1, 'P:tree')]:
        good = 0
        for W, m, d in cases:
            e0 = [x for x, dd in edges(wf(W, m), a, b)[0] if dd == d][0]
            pres = [any(r['fam'] == fam and r['addr'] == W for r in census((e0 + de) / 2, m)['rows']) for de in (-3e-5, 3e-5)]
            good += pres == ([False, True] if d == 'up' else [True, False])
        out[label] = (good, len(cases)); print(f"Check  billiard edge flips, {label}: {good}/{len(cases)}")
    e, m = 1.07, 5; al = math.pi / (2 * m + e); B0 = U(e + 1, al); lo, hi, *_ = cell('RR', e, m)
    iv = (B0 - hi, B0 - lo); rows = census(e / 2, m)['rows']
    hit = [r for r in rows if abs(r['lo'] - iv[0]) < 1e-8 and abs(r['hi'] - iv[1]) < 1e-8]
    rr6 = [r['nf'] for r in census(e / 2, 6)['rows'] if r['addr'] == 'RR']
    out['below'] = dict(interval=iv, billiard_cell=bool(hit), hits=hit[0]['nf'] if hit else None, cos6a=math.cos(6 * al), RR_hits_m6=rr6)
    print(f"Check  below threshold, RR at (m, e) = (5, 1.07): recursion interval ({iv[0]:.6f}, {iv[1]:.6f}); billiard cell: {bool(hit)} "
          f"with {out['below']['hits']} hits (RR at m=6: {rr6} hits); cos 6 alpha = {math.cos(6 * al):+.4f}")
    return out


if __name__ == '__main__':
    res = dict(table1=table1())
    print("Table 2  tree windows above 1/2 (e-edges; * = cut end; [a]/[b] = alive at e -> 1 / e -> 2)")
    res['table2'] = window_table(['R', 'T', 'RS', 'SR', 'RR', 'RT', 'TT', 'RTR'], tree_width, 1, 2, lambda h: 2 * h + 2, edge_kind)
    print("Table 3  partner windows below 1/2")
    res['table3'] = window_table(['', 'R', 'T', 'RR', 'RT', 'TR', 'RTT'], partner_width, 0.5, 1, lambda h: 2 * h + 3)
    res['table4'] = table4(); res['checks'] = checks()
    os.makedirs('data', exist_ok=True)
    with open(OUT, 'w') as f: json.dump(res, f, indent=1, default=str)
    print('->', OUT)
