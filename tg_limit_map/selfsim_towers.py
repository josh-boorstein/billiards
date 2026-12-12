"""[Deposit] Section 5 of III, "Not in range": the renormalization of Proposition 4.1 of III (the copy (S)) applied to the finite points of T_G
in (1/4, 1/2) (towers, two levels deep from every finite seed with q <= 60). Paper III: "The limit map of perpendicular beams in
right triangles III: one continued-fraction rule for the staying finite points on the bottom strip of every scale". Research name:
probes/s980_selfsim_towers.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under tg_limit_map/) and
this paragraph. Imported by towers_overstep.py (partition, predict, same), which runs its towers over the five seeds that are not
in range; the whole run (every G in (1/4, 1/2), q <= 200) is run_all.py --full (python selfsim_towers.py 200 2000, the research
run's parameters).

s980 — queue s979-h: does [CF-SELFSIM]'s σ-renormalization carry finite points of the α → 0 limit calculus (the T_G picture of
§s979 (4)–(5)) to finite points, so that the limit census's finite points form TOWERS?
THE MAP ([CF-SELFSIM], cf_width_laws.md §s663 (8), (8′), PROVED in T_G): for ¼ < G < ½, σ = 4(½ − G) = [0; c₁, c₂, t…], ε₁ = 1 − c₁σ.
(R) [ε₁, 1] is c₁ fold cells [1 − (i+1)σ, 1 − iσ), ℓ = 4i + 2 hits; (S) if c₂ ≡ 0 (mod 4), [0, ε₁) is the whole leg at G″ = ½ − t/4 scaled
by ε₁, type-preserving, a cell of G″ with ℓ″ = 2(N″ + 1) hits mapping to one with N + 1 = Q₂(N″ + 1) + Q₁(⌊s″ + (N″ + 1)t⌋ + 1)
(Q₁ = c₁, Q₂ = c₁c₂ + 1, s″ interior to the cell). Instrument: probes/s979_limit_census.py's EXACT split_fans (the limit calculus, NOT T_G —
their identity is s979-d; so a PASS here is also evidence for s979-d, a FAIL is evidence against it or against the scaling).
PRE-REGISTERED (s980, before any run beyond one smoke test at G″ = 3/8, c₁ ≤ 2, c₂ ∈ {4, 8} — which matched):
 (T1) for every G = p/q ∈ (¼, ½), q ≤ Qmax, and each CF expansion of σ with ≥ 2 digits and c₂ ≡ 0 (4): finite(G) ⇔ finite(G″), and when
      finite the fan list of G is EXACTLY (R)'s c₁ fold fans on top ⊕ G″'s fans scaled by ε₁ with hits from (S)'s formula.
 (T2) TOWERS: iterating the inverse map (c₁ ∈ 1..4, c₂ ∈ {4, 8, 12}) twice from every finite G″ ∈ (¼, ½] at q ≤ 60 gives finite G with the
      predicted fan list (q far beyond Qmax).
 (T3) CONTROL — c₂ ≢ 0 (4), where (S) is not proved: the same predicted fan list must FAIL on a positive share of the finite points (else the
      congruence does not bite and (S) holds more widely — a finding, not a pass).
 Could come out otherwise: (T1)/(T2) a finite G whose bottom is not the scaled G″ leg, or a finite G″ whose image is open (the limit calculus
 would then differ from T_G inside the renormalized piece); (T3) 100 % agreement.
 Read off (NOT pre-registered): (R4) which finite points are tower ROOTS (no c₂ ≡ 0 (4) expansion) and their CF shape; (R5) G < ¼ (σ ∈ (1, 2),
 outside [CF-SELFSIM]): the CF of σ at the finite points and at [NCYL-752]'s 5 non-lifting points.
PRIOR ART: grepped rulings.py 'selfsim' (→ [NCYL-315], [CPRIME-028]: the 8/15 component / height bound, unrelated) and 'tower' (→ SEAM-0xx,
the a₂ = 2 ring towers, unrelated); claims [CF-SELFSIM] (the map, PROVED in T_G, c₂ ≡ 0 (4) only), [TG-COUNT-NT] (cell count
c₁ + c₃ + … + 2 at irrational G, from the same map); general_triangles.md §s979 (5) (the 37 limit-finite points at q ≤ 60, [NCYL-752]).
→ the map is proved for T_G; nobody has applied it to the limit calculus or to the finite points as a set.
DATA: data_index.py --grep selfsim → data/s461_selfsim.json (the 8/15 component, unrelated); data/s979_limit_census_Q60.json (37 points, lift
status) — read here for (R5).
Usage: python probes/s980_selfsim_towers.py [Qmax=200] [cap=6000] → data/s980_selfsim_towers.json
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import json
import math
import sys
import time
from fractions import Fraction as Fr

from limit_census import split_fans, merge


def cf(x):
    """canonical CF digits of a rational x ∈ (0, 1): [0; c1, c2, ...]."""
    out = []
    while x:
        x = 1 / x
        a = math.floor(x)
        out.append(a)
        x -= a
    return out


def expansions(x):
    """both CF expansions of rational x ∈ (0,1) (canonical, last digit > 1 or the single [1]; and the one ending in 1)."""
    c = cf(x)
    alts = [c]
    if c and c[-1] > 1:
        alts.append(c[:-1] + [c[-1] - 1, 1])
    elif c and c[-1] == 1 and len(c) >= 2:
        alts.append(c[:-2] + [c[-2] + 1])
    return alts


def val(digits):
    """[0; d1, d2, ...] as a Fraction ([] → 0)."""
    x = Fr(0)
    for d in reversed(digits):
        x = 1 / (d + x)
    return x


def partition(G, cap):
    closed, opened = split_fans(2 * G, cap=cap, maxpieces=40000)
    fans = merge(closed)
    return opened, [(lo, hi, len(st)) for lo, hi, st in fans]


def predict(fans2, c1, c2, t):
    """(R) ⊕ (S): G's fan list from G″'s (fans2 = [(lo, hi, hits)]), σ = [0; c1, c2 + t]."""
    sig = 1 / (c1 + 1 / (c2 + t))
    e1 = 1 - c1 * sig
    Q1, Q2 = c1, c1 * c2 + 1
    out = []
    for lo, hi, h in fans2:
        N2 = h // 2 - 1
        s2 = (lo + hi) / 2
        N = Q2 * (N2 + 1) + Q1 * (math.floor(s2 + (N2 + 1) * t) + 1) - 1
        out.append((e1 * lo, e1 * hi, 2 * (N + 1)))
    for i in reversed(range(c1)):
        out.append((1 - (i + 1) * sig, 1 - i * sig, 4 * i + 2))
    return sorted(out)


def same(a, b):
    return len(a) == len(b) and all(x == y for x, y in zip(sorted(a), sorted(b)))


def main(Qmax=200, cap=6000):
    t0 = time.time()
    cache = {}

    def part(G):
        if G not in cache:
            cache[G] = partition(G, cap)
        return cache[G]

    rows = []
    Gs = sorted({Fr(p, q) for q in range(2, Qmax + 1) for p in range(1, q) if Fr(1, 4) < Fr(p, q) < Fr(1, 2)})
    for G in Gs:
        op, fans = part(G)
        sig = 2 - 4 * G
        row = {'G': str(G), 'q': G.denominator, 'finite': op == 0, 'open': float(op), 'nfans': len(fans),
               'hits': [h for _, _, h in fans], 'cf': cf(sig), 'maps': []}
        for d in expansions(sig):
            if len(d) < 2:
                continue
            c1, c2, t = d[0], d[1], val(d[2:])
            G2 = Fr(1, 2) - t / 4
            op2, fans2 = part(G2)
            pred = predict(fans2, c1, c2, t) if op2 == 0 else None
            row['maps'].append({'digits': d, 'c2mod4': c2 % 4, 'G2': str(G2), 'finite2': op2 == 0,
                                'fin_agree': (op == 0) == (op2 == 0),
                                'struct': (pred is not None and op == 0 and same(pred, fans))})
        rows.append(row)
    # (T1) / (T3)
    T1 = [(r['G'], m) for r in rows for m in r['maps'] if m['c2mod4'] == 0]
    T1_fin_fail = [(g, m['digits']) for g, m in T1 if not m['fin_agree']]
    T1_struct_fail = [(g, m['digits']) for g, m in T1 if m['finite2'] and not m['struct']]
    T3 = [(r['G'], m, r['finite']) for r in rows for m in r['maps'] if m['c2mod4'] != 0 and r['finite'] and m['finite2']]
    T3_struct_ok = sum(1 for _, m, _ in T3 if m['struct'])
    T3_fin = [(r['G'], m) for r in rows for m in r['maps'] if m['c2mod4'] != 0]
    T3_fin_agree = sum(1 for _, m in T3_fin if m['fin_agree'])
    # (T2) towers, two levels from finite G″ ∈ (¼, ½] at q ≤ 60
    seeds = [Fr(p, q) for q in range(2, 61) for p in range(1, q) if Fr(1, 4) < Fr(p, q) <= Fr(1, 2) and Fr(p, q).denominator == q]
    seeds = [g for g in seeds if part(g)[0] == 0]
    T2 = []
    print('census done', len(rows), 'seeds', len(seeds), round(time.time() - t0, 1), flush=True)
    for g2 in seeds:
        level = [g2]
        for depth in (1, 2):
            nxt = []
            for gg in level:
                op2, fans2 = part(gg)
                t = 2 - 4 * gg
                for c1 in range(1, 5):
                    for c2 in (4, 8, 12):
                        if depth == 2 and (c1 > 2 or c2 > 8):
                            continue
                        sig = 1 / (c1 + 1 / (c2 + t))
                        G = Fr(1, 2) - sig / 4
                        tt = time.time()
                        op, fans = partition(G, cap * 4)
                        if time.time() - tt > 5:
                            print('slow T2', gg, c1, c2, G.denominator, round(time.time() - tt, 1), 'open', float(op), flush=True)
                        pred = predict(fans2, c1, c2, t)
                        T2.append({'seed': str(g2), 'from': str(gg), 'depth': depth, 'c1': c1, 'c2': c2, 'G': str(G), 'q': G.denominator,
                                   'finite': op == 0, 'struct': op == 0 and same(pred, fans), 'nfans': len(fans)})
                        if depth == 1 and c1 <= 2 and c2 <= 8:
                            nxt.append(G)
            level = nxt
    T2_fail = [r for r in T2 if not (r['finite'] and r['struct'])]
    # (R4) roots: finite points in (¼, ½) with no c₂ ≡ 0 (4) expansion
    roots = [{'G': r['G'], 'cf': r['cf'], 'hits': r['hits']} for r in rows if r['finite']
             and not any(m['c2mod4'] == 0 for m in r['maps'])]
    # (R5) G < ¼
    R5 = []
    try:
        cen = json.load(open('data/limit_census_Q60.json'))
        for p in cen:
            G = Fr(p['G'])
            sig = 2 - 4 * G
            R5.append({'G': p['G'], 'sigma': str(sig), 'cf_sigma': [math.floor(sig)] + cf(sig - math.floor(sig)),
                       'lift_ok': p['lift_ok'], 'degenerate': bool(p['degenerate']), 'hits': p['hits']})
    except FileNotFoundError:
        pass
    summary = {
        'Qmax': Qmax, 'cap': cap, 'n_G': len(rows), 'n_finite': sum(r['finite'] for r in rows),
        'T1_n': len(T1), 'T1_n_finite_pairs': sum(1 for _, m in T1 if m['finite2']),
        'T1_finiteness_fail': T1_fin_fail[:50], 'T1_struct_fail': T1_struct_fail[:50],
        'T1_HOLDS': not T1_fin_fail and not T1_struct_fail,
        'T2_n': len(T2), 'T2_fail': T2_fail[:50], 'T2_HOLDS': not T2_fail, 'T2_maxq': max(r['q'] for r in T2) if T2 else None,
        'T3_n_finite_pairs': len(T3), 'T3_struct_ok': T3_struct_ok,
        'T3_n_maps': len(T3_fin), 'T3_fin_agree': T3_fin_agree,
        'T3_CONTROL_FIRES': T3_struct_ok < len(T3),
        'R4_n_roots': len(roots), 'secs': round(time.time() - t0, 1)}
    json.dump({'summary': summary, 'rows': rows, 'T2': T2, 'roots': roots, 'R5': R5},
              open('data/selfsim_towers.json', 'w'), indent=1, default=str)
    print(json.dumps(summary, indent=1, default=str))


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 200, int(sys.argv[2]) if len(sys.argv) > 2 else 6000)
