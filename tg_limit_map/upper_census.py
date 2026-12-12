"""[Deposit] Section 5 of III, "Beyond the bottom strips": the upper strips of the scales K = 1, 2, 3 carry 21, 12 and 8 finite points staying
at the scale (every level <= K + 2) with q <= 500. The research file is the independent audit's census (T2,
audits/s1004b_audit_panels.md), which reproduced the ledger's scratch census: an exact T_G walk from the centre of every s-atom of
size 1/q, with no normal form; a capped atom is re-run and cross-checked with the room normal form. Paper III: "The limit map of
perpendicular beams in right triangles III: one continued-fraction rule for the staying finite points on the bottom strip of every
scale". Research name: data/scratch/s1004/audit_b/t2_census.py, copied verbatim except imports (deposit names), paths (data/ and
figs/ under tg_limit_map/) and this paragraph. Run through run_all.py (python upper_census.py K 500, K = 1, 2, 3).

T2: EXACT T_G in-range census, NO normal form. G finite iff every s-atom centre (size 1/q, all of s in (0,1), ladder included)
folds before reaching level K+3. Witness of 'not finite' = an atom that climbs (a cap is re-run at 20x and cross-checked with own NF).
Scored: [W-CF]_K on the bottom strip, EMPTY middle strip, 4 | q at every finite point, upper-strip list (§s1004b (4)).
usage: t2_census.py K Q [capmult]"""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
import sys, json, math, time
sys.path[:0] = ['.']
from fractions import Fraction as Fr
from collections import Counter
import numpy as np
from upper_lib import tg_vec, tg_pt, nfK, panel, wcfK, coprime
K, Q = int(sys.argv[1]), int(sys.argv[2]); cm = int(sys.argv[3]) if len(sys.argv) > 3 else 200
lo, hi = panel(K); bot = Fr(1, 2 * (K * K + 5 * K + 5)); mid = Fr(1, 2 * (K + 2) ** 2)
t0 = time.time(); summ = Counter(); fins = []; bad = []; capinfo = []
for G in coprime(2, Q, lo, hi):
    q = G.denominator; cap = cm * q + 2000
    strip = 'bottom' if G <= bot else ('middle' if G <= mid else 'upper')
    r = tg_vec(G, K + 3, 20 * q + 500, stop_on_nonfold=True)
    out = r['out']
    if (out == 2).any(): fin = False
    elif (out == 1).all(): fin = True
    else:                                   # no climb yet: continue the unresolved atoms one by one at the full cap
        fin = True; ks = r['ks'][out == 3]; ncap = 0; nopen = 0
        for k in ks:
            s = Fr(2 * int(k) + 1, 2 * q); t = tg_pt(G, s, K + 3, cap)
            if t[0] == 'climb': fin = False; break
            if t[0] == 'cap':
                fin = False; ncap += 1; nopen += nfK(G, K, s)[0] == 'open'; break
        if ncap: capinfo.append((str(G), ncap, nopen)); summ['verdict_by_cap'] += 1; summ['cap_nf_open'] += nopen
    summ['tested_' + strip] += 1; summ['finite_' + strip] += fin
    if fin:
        fins.append(str(G)); summ['finite_q_mod4_%d' % (q % 4)] += 1
    if strip == 'bottom' and fin != wcfK(G, K): bad.append(('wcf', str(G), fin))
    if strip == 'middle' and fin: bad.append(('middle', str(G)))
    if fin and q % 4: bad.append(('4q', str(G)))
json.dump(dict(K=K, Q=Q, capmult=cm, summary=dict(summ), bad=bad, finite=fins, caps=capinfo, sec=round(time.time() - t0)),
          open('data/upper_census_K%d_Q%d.json' % (K, Q), 'w'), indent=1)
print(K, Q, dict(summ), 'bad', bad[:10], 'caps', len(capinfo), 'sec', round(time.time() - t0))
