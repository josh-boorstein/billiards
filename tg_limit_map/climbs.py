"""[Deposit] Section 4 of II, after Theorem 4.2: "Climbs to level K + 3 do occur (for instance at G = 1/33, on the middle strip of scale 2, and
at G = 1020/22931, on the bottom strip of scale 1)": 399 launches at each of seven G, followed exactly to the fold, and the number
reaching level K + 3. Paper II: "The limit map of perpendicular beams in right triangles II: rooms and the Aaronson--Keane walk".
Research name: data/scratch/s1094/r11_climb.py (a scratch script of the research repository), copied verbatim except imports
(deposit names), paths (data/ and figs/ under tg_limit_map/; no copy into the paper's source tree) and this paragraph. Run through
run_all.py.

R11(b): do launches climb to level K+3 (leave Thm 4.2's description) on the bottom / middle strip? Exact."""
import _setup  # noqa: F401  (deposit: this directory on the path, cwd = tg_limit_map/)
from fractions import Fraction as F
from math import floor
def T(G, mu, y):
    s = 1 if y > 0 else -1; mu2 = mu + s; n = floor(y - mu2*G + F(1, 2))
    return mu2, y - 2*mu2*G - 2*n
def scale(G):
    xi = 1/(2*G); K = -1
    while not ((K+1)*(K+2) < xi < (K+2)*(K+3)): K += 1
    strip = 'bottom' if xi > (K+2)*(K+3)-1 else ('middle' if xi >= (K+2)**2 else 'upper')
    return K, strip
out = []
for G in [F(1,23)+F(1,997), F(3,68), F(1,15)+F(1,991), F(1,13)+F(1,1999), F(2,61), F(1,41)+F(1,2003), F(1,33)]:
    K, strip = scale(G); hit = 0; tot = 0
    for k in range(1, 400):
        s = F(k, 400) + F(1, 100003); mu, y = 0, s/2; top = 0
        for _ in range(20000):
            nxt = T(G, mu, y)
            if nxt == (-mu - (1 if y > 0 else -1), y): break   # fold
            mu, y = nxt; top = max(top, mu)
        tot += 1; hit += top >= K + 3
    out.append((str(G), K, strip, hit, tot))
for o in out: print(o)
