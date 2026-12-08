"""[Deposit] Table A.3 row 11, Problem 1: the prong-length tails of five trapezoid families. Paper: "Non-periodic perpendicular billiards in rational polygons of every odd denominator N >= 15". Research name: probes/s931_twist_survey.py, copied verbatim except imports (deposit names), paths (data/ and figs/ under odd_polygons/) and this paragraph. Run through run_all.py; the usage lines below are the research repo's. Bracketed IDs and section marks (§sNNN) refer to the project's internal ledgers.

s931 keeper (queue `s931-b`, first step): the TWIST TORUS of trapezoids WITHOUT a π/N corner — does the set of twists where a prong
fails to end have INTERIOR? (float survey; the instrument is `probes/s931_twist_walk.py`).

SETTING (§s931 (1)). A trapezoid (a0, a1, N − a1, N − a0)/N, both base angles acute, rescaled by 1/t = two fixed right-triangle caps ⊕ a
strip; a class ray crossing the strip in direction kπ/(2N) (k odd) is shifted by α_k·2h (fold), α_k = D tan(kπ/2N)/2h mod 1. The slice
t ∈ (0, t_max) is the line D ↦ (α_k) in T^r, r = (N − 1)/2, dense when the tangents are ℚ-independent. The prong data (word, end) is
locally constant off the walls, so a set of α of POSITIVE MEASURE where some prong never reaches a vertex or a perpendicular side (CAPPED,
stable up the cap ladder) is an OPEN bad set crossed by the line on intervals of t: non-CP / (M⁺) failure on an open set of side lengths —
[POLY-ZERO-ONE]'s open case non-empty, `s929-c` refuted. Conversely, if prongs end at a.e. α with p = 0 (no vertex end off the walls), every
interval of t off the walls has p = 0 ⟹ (M⁺) there (Theorem P), and the bad set on the slice lies on the walls.

PRE-REGISTERED (s931, before any survey row).
  Question (Q): for each family, the fraction f(cap) of uniform α ∈ T^r at which SOME prong caps, at caps 2·10³ → 2·10⁴ → 10⁵ steps
  (re-walking only the capped prongs — the escalation re-runs the capped region only), and the distribution of strip transits per prong.
  Hypothesis under test (H): f(cap) → 0 up the ladder on every family (bad set null), with transit counts bounded or light-tailed.
  Refuted by: f(10⁵) > 0 stable from 2·10⁴ to 10⁵ on a family (a positive-measure set of non-ending prongs).
  Could come out otherwise: Wright's Thm 1.7 ([LIT-049]) puts non-CP surfaces in every cylinder-rank-≥2 orbit closure; nothing known keeps
  them off a fixed direction on this twist family.
  Controls: (negative) the π/N-cap families (1,2,5,6)/7, (1,3,4,6)/7 must give f = 0 and ≤ 2 transits (§s931 Theorem T); the instrument
  reproduces the real trapezoid on every slot (`data/scratch/s931/tw_validate*.py`: 0 mismatches on 15 rows incl. (2,7,8,13)/15, (2,3,6,7)/9,
  (3,4,5,6)/9). ⚠ NO positive control for an open bad set exists at odd N (none has ever been seen) — a capped prong is reported with its
  α for an exact follow-up, not read as non-CP on its own. ⚠ 'err' = the float walk landed numerically on a vertex: counted, not bad.
PRIOR ART: §s931 (the twist torus, Theorem T); [LIT-049] (Wright, cylinder deformations: rank ≥ 2 ⟹ non-CP surfaces in the orbit closure;
  parallel classes, not a fixed direction); §s929 (1), §s930 (2) (free shapes of (2,7,8,13)/15 at isolated t*, two equal loops);
  `rulings.py --grep` *twist torus*, *dense line* → none; *cylinder deformation* → [LIT-049].
DATA: `data_index.py --grep twist` → none.
Output: data/s931_twist_survey.json.  Usage: python probes/s931_twist_survey.py [nsamp]
"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = odd_polygons/)
import collections
import json
import math
import random
import sys

import twist_walk as T

FAMS = [([1, 2, 5, 6], 7), ([1, 3, 4, 6], 7),                      # negative controls (π/N cap)
        ([2, 3, 6, 7], 9), ([3, 4, 5, 6], 9), ([2, 3, 8, 9], 11), ([2, 5, 6, 9], 11), ([3, 4, 7, 8], 11),
        ([3, 5, 8, 10], 13), ([2, 7, 8, 13], 15)]
CAPS = [2000, 20000, 100000]


def slots_of(a, N):
    idx = [0]
    for j in range(1, 4):
        idx.append(idx[-1] + 2 * (N - a[j]))
    idx = [x % (4 * N) for x in idx]
    out = []
    for i in range(4):
        for s in range(1, 2 * a[i]):
            d = (idx[i] + s) % (4 * N)
            if d % 2 == 1:
                out.append((i, d))
    return out


def run(nsamp):
    rep = {}
    for a, N in FAMS:
        h = math.sin(a[1] * math.pi / N)
        b3 = h / math.sin(a[0] * math.pi / N)
        rnd = random.Random(931 + N * 100 + a[1])
        slots = slots_of(a, N)
        assert len(slots) == 2 * N
        ks = list(range(1, N, 2))
        trans = collections.Counter()
        capped, errs = [], 0
        for n in range(nsamp):
            al = {k: rnd.random() for k in ks}
            M = T.setup(a, b3, al, N)
            for (i, d) in slots:
                r = T.walk(M, i, d, cap=CAPS[0])
                if r[0] == 'cap':
                    capped.append((n, al, i, d, [r[3]]))
                elif r[0] == 'err':
                    errs += 1
                else:
                    trans[r[3]] += 1
        frac = {CAPS[0]: len({c[0] for c in capped}) / nsamp}
        live = capped
        for cap in CAPS[1:]:
            nxt = []
            for (n, al, i, d, tr) in live:
                M = T.setup(a, b3, al, N)
                r = T.walk(M, i, d, cap=cap)
                if r[0] == 'cap':
                    nxt.append((n, al, i, d, tr + [r[3]]))
                else:
                    trans[r[3]] += 1
            live = nxt
            frac[cap] = len({c[0] for c in live}) / nsamp
        tr_sorted = sorted(trans.elements())
        q = lambda p: tr_sorted[min(len(tr_sorted) - 1, int(p * len(tr_sorted)))] if tr_sorted else None
        rep[f'{a}/{N}'] = dict(nsamp=nsamp, r=len(ks), frac_capped=frac, errs=errs, n_prongs=nsamp * len(slots),
                               transits_max=max(trans) if trans else None, transits_q50=q(0.5), transits_q99=q(0.99),
                               transits_q999=q(0.999), transits_hist={k: trans[k] for k in sorted(trans)[:12]},
                               capped_examples=[dict(alpha={k: round(v, 15) for k, v in al.items()}, slot=[i, d], transits=tr)
                                                for (n, al, i, d, tr) in live[:10]])
        r_ = rep[f'{a}/{N}']
        print(f'{a}/{N} r={r_["r"]} capped frac {frac}  transits q50/q99/q999/max {r_["transits_q50"]}/{r_["transits_q99"]}/'
              f'{r_["transits_q999"]}/{r_["transits_max"]}  errs {errs}', flush=True)
    return rep


if __name__ == '__main__':
    nsamp = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    rep = run(nsamp)
    json.dump(rep, open('data/s931_twist_survey.json', 'w'), indent=1)
