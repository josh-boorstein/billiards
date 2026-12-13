"""[Deposit] Section 7, "On the class", the scale K = -1 part of "several hundred points of the class with -1 <= K <= 5": strip_lift.analyse at
the 190 class points with q <= 300 (every check passes except q_ndiv, which needs c = 1 separately). Paper: "Non-degenerate finite
points of a limit map lift to irrational right triangles with finitely many perpendicular beams" (in preparation). Research name:
data/scratch/s1007/km1_lift.py (a scratch driver of the research repository), copied verbatim except imports (deposit names),
paths (data/ and figs/ under irrational_beams/) and this paragraph. Run through run_all.py.

s1007 T2 cross-check: run the s1005 strip-lift keeper's analyse() at K = -1 (c = 1) on the class 1/(2G) = [1; a1..an].
Predicted from the text: every check passes except q_ndiv (c^2 - 1 = 0, Step 9's last clause needs a c = 1 case)."""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = irrational_beams/)
import sys, json, time
from fractions import Fraction as Fr
sys.argv = sys.argv[:1]
import strip_lift as S
Qmax = 300
pts = S.class_points(-1, Qmax)
print('points', len(pts)); t0 = time.time()
tally = {k: 0 for k in S.KEYS}; rows = []; fails = []
for G in pts:
    r = S.analyse(G, -1); rows.append(r)
    for k in S.KEYS:
        if r.get(k): tally[k] += 1
    bad = [k for k in S.KEYS if not r.get(k) and k != 'q_ndiv']
    if bad: fails.append((str(G), bad, r.get('why')))
print({k: '%d/%d' % (v, len(pts)) for k, v in tally.items()})
print('ell_reduced_ctrl true:', sum(bool(r.get('ell_reduced_ctrl')) for r in rows), ' ctrl_noprefix true:', sum(bool(r.get('ctrl_noprefix')) for r in rows))
print('fails (excluding q_ndiv):', fails[:8]); print('secs %.0f' % (time.time() - t0))
json.dump(rows, open('data/strip_lift_km1.json', 'w'), indent=0, default=str)
